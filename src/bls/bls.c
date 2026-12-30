/*
 * BLS signatures, draft-irtf-cfrg-bls-signature. See include/elips/bls.h and
 * MATHEMATICS.md Section 6.5 (HKDF KeyGen, single multi-pairing verification,
 * rogue-key attack derivation, and BLS_POP_ vs. BLS_SIG_ random-oracle domain
 * isolation).
 *
 * Deliberately a thin layer. Everything below it -- hash-to-curve with the
 * registered RFC 9380 suite, the compressed encodings, subgroup checks, the
 * pairing -- is already pinned against published vectors and against py_ecc,
 * and was verified to agree with py_ecc's BLS byte for byte before this file
 * was written. What is genuinely new here is KeyGen, the aggregation paths,
 * and the input validation.
 *
 * ON SCALAR MULTIPLICATION. Secrets go through ep_mul_glv and ep2_mul_glv.
 *
 * They did not always. This file used to call the plain fixed-window ladders
 * on purpose, because under clang the GLV paths read max|t| = 32.97 -> 69.36
 * in dudect while the plain ladders read 0.94 and 1.40. That was issue #30: a
 * masked select clang compiled into a branch on a borrow derived from the
 * secret scalar, inside the GLV divider. It was fixed in 49087be, and the same
 * defect in redc_lin -- which the divider also reaches, through fp_inv -- in
 * 67b0d4d. The note here said the decision should then be revisited with a
 * benchmark rather than assumed, and issue #38 is that revisit.
 *
 * What was measured before switching, on an Intel Xeon at 2.10 GHz:
 *
 *   STRUCTURAL. Every conditional branch inside ep_mul_glv and ep2_mul_glv is
 *   on a public value: the loop index of glv_divrem, whose kbits is public and
 *   a compile-time constant here; the window-table size; and the stack canary.
 *   There are FEWER of them than in the plain ladders that were already
 *   trusted with the same secret -- 3 against 8 under clang. This is the check
 *   that matters most, because it is the one #30 would have failed.
 *
 *   STATISTICAL, at four times the default sample count, three runs each,
 *   under both compilers: GLV reads 0.99 to 2.25, and the plain ladders read
 *   0.95 to 2.63 at the same n. The same harness in the same session finds a
 *   planted one-multiply leak at 70 to 104 and the variable-time control at
 *   956 to 2382, so it is not merely failing to look.
 *
 * Signing is still the one place in this library where a scalar is a long-term
 * secret, so if either check regresses this decision is the first thing to
 * reconsider, not the last.
 */
#include "elips/bls.h"

#include <string.h>

#include "elips/ec.h"
#include "elips/hash_to_curve.h"
#include "elips/pairing.h"
#include "elips/random.h"
#include "elips/serialize.h"
#include "elips/sha256.h"
#include "elips/sysrand.h"

#include "hkdf.h"

/* The registered ciphersuite strings, and not parameters.
 *
 * ONE SCHEME THROUGHOUT: proof of possession. The draft defines three, and the
 * first cut of this file mixed two of them -- it signed under the basic
 * scheme's NUL_ tag and aggregated under the proof-of-possession rules. The
 * cross-check against py_ecc caught it immediately, which is what it is for.
 * Mixing is not a constant to fix, it is an API that cannot work: a signature
 * made under one tag is not a signature under the other, so the aggregate
 * paths would have silently refused signatures this same file produced.
 *
 * Proof of possession is the one the ecosystem deploys, and it is the only one
 * of the three under which every function in elips/bls.h is meaningful.
 *
 * Note the tags differ by more than a suffix: a proof of possession is signed
 * under BLS_POP_, not BLS_SIG_, so a proof can never be replayed as a
 * signature over a message that happens to equal an encoded public key. */
static const char DST_SIG[] = "BLS_SIG_BLS12381G2_XMD:SHA-256_SSWU_RO_POP_";
static const char DST_POP[] = "BLS_POP_BLS12381G2_XMD:SHA-256_SSWU_RO_POP_";
#define DST_SIG_LEN (sizeof DST_SIG - 1)
#define DST_POP_LEN (sizeof DST_POP - 1)

/* KeyGen's HKDF output length: ceil((1.5 * ceil(log2(r))) / 8) = 48 for the
 * 255-bit order of BLS12-381. Wider than the order on purpose, so reducing it
 * leaves no measurable bias. */
#define KEYGEN_L 48

/* ------------------------------------------------------------ scalars ---- */

/* 32 bytes big-endian -> limbs little-endian. Returns 0 if the value is a
 * valid secret key: strictly less than the order, and not zero. */
static int sk_to_limbs(limb_t *k, const uint8_t sk[ELIPS_BLS_SK_BYTES])
{
    memset(k, 0, ELIPS_ORDER_LIMBS * sizeof(limb_t));
    for (int i = 0; i < ELIPS_BLS_SK_BYTES; i++) {
        int weight = ELIPS_BLS_SK_BYTES - 1 - i;
        if (weight / 8 < ELIPS_ORDER_LIMBS)
            k[weight / 8] |= (limb_t)sk[i] << (8 * (weight % 8));
    }
    if (!elips_scalar_is_reduced(k)) return ELIPS_BLS_ERR_INVALID;

    limb_t acc = 0;
    for (int i = 0; i < ELIPS_ORDER_LIMBS; i++) acc |= k[i];
    if (acc == 0) return ELIPS_BLS_ERR_INVALID;   /* zero has no public key */
    return ELIPS_BLS_OK;
}

static void limbs_to_sk(uint8_t sk[ELIPS_BLS_SK_BYTES], const limb_t *k)
{
    memset(sk, 0, ELIPS_BLS_SK_BYTES);
    for (int i = 0; i < ELIPS_BLS_SK_BYTES; i++) {
        int weight = ELIPS_BLS_SK_BYTES - 1 - i;
        if (weight / 8 < ELIPS_ORDER_LIMBS)
            sk[i] = (uint8_t)(k[weight / 8] >> (8 * (weight % 8)));
    }
}

/* ------------------------------------------------------------- keygen ---- */

int elips_bls_keygen(uint8_t sk[ELIPS_BLS_SK_BYTES],
                     const uint8_t *ikm, size_t ikm_len)
{
    if (sk == NULL || ikm == NULL || ikm_len < 32) return ELIPS_BLS_ERR_INVALID;

    uint8_t salt[ELIPS_SHA256_DIGEST];
    uint8_t prk[ELIPS_HMAC_BYTES];
    uint8_t okm[KEYGEN_L];
    uint8_t ikm0[512];
    const uint8_t info[2] = { (uint8_t)(KEYGEN_L >> 8), (uint8_t)(KEYGEN_L & 0xff) };

    if (ikm_len > sizeof ikm0 - 1) return ELIPS_BLS_ERR_INVALID;
    memcpy(ikm0, ikm, ikm_len);
    ikm0[ikm_len] = 0x00;                       /* IKM || I2OSP(0, 1) */

    /* salt starts as the literal, then is rehashed at the top of every pass.
     * The loop can only repeat if the reduction lands on zero, which is a
     * 2^-255 event; it is written out rather than assumed away because the
     * draft specifies it. */
    static const char salt0[] = "BLS-SIG-KEYGEN-SALT-";
    elips_sha256(salt, salt0, sizeof salt0 - 1);

    int rc = ELIPS_BLS_ERR_INVALID;
    for (int attempt = 0; attempt < 8; attempt++) {
        elips_hkdf_extract(prk, salt, sizeof salt, ikm0, ikm_len + 1);
        if (elips_hkdf_expand(okm, sizeof okm, prk, info, sizeof info) != 0)
            break;

        /* OS2IP(okm) mod r. okm is 48 bytes big-endian, the order is 4 limbs. */
        limb_t wide[(KEYGEN_L + 7) / 8];
        memset(wide, 0, sizeof wide);
        for (int i = 0; i < KEYGEN_L; i++) {
            int weight = KEYGEN_L - 1 - i;
            wide[weight / 8] |= (limb_t)okm[i] << (8 * (weight % 8));
        }
        elips_scalar_reduce_wide(wide, (int)(sizeof wide / sizeof wide[0]));

        limb_t acc = 0;
        for (int i = 0; i < ELIPS_ORDER_LIMBS; i++) acc |= wide[i];
        if (acc != 0) { limbs_to_sk(sk, wide); rc = ELIPS_BLS_OK; }
        memset(wide, 0, sizeof wide);
        if (rc == ELIPS_BLS_OK) break;

        elips_sha256(salt, salt, sizeof salt);
    }

    memset(prk, 0, sizeof prk);
    memset(okm, 0, sizeof okm);
    memset(ikm0, 0, sizeof ikm0);
    return rc;
}

int elips_bls_keygen_random(uint8_t sk[ELIPS_BLS_SK_BYTES])
{
    uint8_t ikm[32];
    if (elips_random_bytes(ikm, sizeof ikm) != 0) return ELIPS_BLS_ERR_RANDOM;
    int rc = elips_bls_keygen(sk, ikm, sizeof ikm);
    memset(ikm, 0, sizeof ikm);
    return rc;
}

/* --------------------------------------------------------------- keys ---- */

int elips_bls_sk_to_pk(uint8_t pk[ELIPS_BLS_PK_BYTES],
                       const uint8_t sk[ELIPS_BLS_SK_BYTES])
{
    if (pk == NULL || sk == NULL) return ELIPS_BLS_ERR_INVALID;
    limb_t k[ELIPS_ORDER_LIMBS];
    int rc = sk_to_limbs(k, sk);
    if (rc != ELIPS_BLS_OK) return rc;

    ep_t G1, P;
    ep_generator(&G1);
    ep_mul_glv(&P, &G1, k, ELIPS_ORDER_BITS);   /* see the note at the top */
    memset(k, 0, sizeof k);

    if (ep_is_infinity(&P)) return ELIPS_BLS_ERR_BAD_KEY;
    ep_write_compressed(pk, &P);
    return ELIPS_BLS_OK;
}

static int read_pk(ep_t *out, const uint8_t pk[ELIPS_BLS_PK_BYTES])
{
    if (ep_read_compressed(out, pk) != ELIPS_SER_OK) return ELIPS_BLS_ERR_BAD_KEY;
    /* KeyValidate: the identity is a valid encoding and a useless key, and
     * accepting it lets a signer claim membership with no key at all. */
    if (ep_is_infinity(out)) return ELIPS_BLS_ERR_BAD_KEY;
    return ELIPS_BLS_OK;
}

static int read_sig(ep2_t *out, const uint8_t sig[ELIPS_BLS_SIG_BYTES])
{
    if (ep2_read_compressed(out, sig) != ELIPS_SER_OK) return ELIPS_BLS_ERR_BAD_SIG;
    return ELIPS_BLS_OK;
}

int elips_bls_pk_validate(const uint8_t pk[ELIPS_BLS_PK_BYTES])
{
    if (pk == NULL) return ELIPS_BLS_ERR_INVALID;
    ep_t P;
    return read_pk(&P, pk);
}

/* --------------------------------------------------- sign and verify ---- */

static int core_sign(uint8_t sig[ELIPS_BLS_SIG_BYTES],
                     const uint8_t sk[ELIPS_BLS_SK_BYTES],
                     const uint8_t *msg, size_t msg_len,
                     const char *dst, size_t dst_len)
{
    limb_t k[ELIPS_ORDER_LIMBS];
    int rc = sk_to_limbs(k, sk);
    if (rc != ELIPS_BLS_OK) return rc;

    ep2_t H, S;
    if (elips_hash_to_g2(&H, msg, msg_len, (const uint8_t *)dst, dst_len) != 0) {
        memset(k, 0, sizeof k);
        return ELIPS_BLS_ERR_INVALID;
    }
    ep2_mul_glv(&S, &H, k, ELIPS_ORDER_BITS);   /* see the note at the top */
    memset(k, 0, sizeof k);

    ep2_write_compressed(sig, &S);
    return ELIPS_BLS_OK;
}

/* e(-G1, sig) * prod_i e(pk_i, H(m_i)) == 1.
 *
 * Written as one multi-pairing rather than n+1 separate ones so it costs one
 * final exponentiation instead of n+1.
 *
 * THE CALLER OWNS THE ARRAYS and leaves slot 0 empty; this fills it with the
 * negated generator. An earlier version took the caller's arrays and copied
 * them into its own, which was a second full set of points on the stack. At
 * the aggregate width that is about 55 KB, and WebAssembly's default stack is
 * 64 KB: the copy turned a working function into "memory access out of
 * bounds" in the browser while being invisible on a host with an 8 MB stack.
 * Negating the generator rather than the signature also leaves the caller's
 * bytes untouched.
 *
 * The final exponentiation returns e^3 on BLS12 (see pairing.h). That does not
 * affect this: the group has prime order r with gcd(3, r) = 1, so a cube is 1
 * exactly when the value is. */
static int pairing_check(ep_t *P, ep2_t *Q, size_t n)
{
    ep_t G1;
    ep_generator(&G1);
    ep_neg(&P[0], &G1);

    fp12_t f;
    if (!elips_pairing_multi(f, P, Q, n + 1)) return ELIPS_BLS_ERR_VERIFY;

    fp12_t one;
    fp12_set_one(one);
    return fp12_eq(f, one) ? ELIPS_BLS_OK : ELIPS_BLS_ERR_VERIFY;
}

int elips_bls_sign(uint8_t sig[ELIPS_BLS_SIG_BYTES],
                   const uint8_t sk[ELIPS_BLS_SK_BYTES],
                   const uint8_t *msg, size_t msg_len)
{
    if (sig == NULL || sk == NULL || (msg == NULL && msg_len)) return ELIPS_BLS_ERR_INVALID;
    return core_sign(sig, sk, msg, msg_len, DST_SIG, DST_SIG_LEN);
}

static int core_verify(const uint8_t pk[ELIPS_BLS_PK_BYTES],
                       const uint8_t *msg, size_t msg_len,
                       const uint8_t sig[ELIPS_BLS_SIG_BYTES],
                       const char *dst, size_t dst_len)
{
    if (pk == NULL || sig == NULL || (msg == NULL && msg_len)) return ELIPS_BLS_ERR_INVALID;

    ep_t P;
    int rc = read_pk(&P, pk);
    if (rc != ELIPS_BLS_OK) return rc;

    ep2_t S;
    rc = read_sig(&S, sig);
    if (rc != ELIPS_BLS_OK) return rc;

    ep_t  Pv[2];
    ep2_t Qv[2];
    ep_copy(&Pv[1], &P);
    ep2_copy(&Qv[0], &S);
    if (elips_hash_to_g2(&Qv[1], msg, msg_len, (const uint8_t *)dst, dst_len) != 0)
        return ELIPS_BLS_ERR_INVALID;

    return pairing_check(Pv, Qv, 1);
}

int elips_bls_verify(const uint8_t pk[ELIPS_BLS_PK_BYTES],
                     const uint8_t *msg, size_t msg_len,
                     const uint8_t sig[ELIPS_BLS_SIG_BYTES])
{
    return core_verify(pk, msg, msg_len, sig, DST_SIG, DST_SIG_LEN);
}

/* -------------------------------------------------------- aggregation ---- */

int elips_bls_aggregate(uint8_t out[ELIPS_BLS_SIG_BYTES],
                        const uint8_t *sigs, size_t n)
{
    if (out == NULL || sigs == NULL || n == 0) return ELIPS_BLS_ERR_INVALID;

    ep2_t acc, S;
    int rc = read_sig(&acc, sigs);
    if (rc != ELIPS_BLS_OK) return rc;

    for (size_t i = 1; i < n; i++) {
        rc = read_sig(&S, sigs + i * ELIPS_BLS_SIG_BYTES);
        if (rc != ELIPS_BLS_OK) return rc;
        ep2_add(&acc, &acc, &S);
    }
    ep2_write_compressed(out, &acc);
    return ELIPS_BLS_OK;
}

int elips_bls_aggregate_verify(const uint8_t *pks, size_t n,
                               const uint8_t *const *msgs, const size_t *msg_lens,
                               const uint8_t sig[ELIPS_BLS_SIG_BYTES])
{
    enum { MAXN = 63 };          /* bounds the stack arrays below */
    if (pks == NULL || msgs == NULL || msg_lens == NULL || sig == NULL)
        return ELIPS_BLS_ERR_INVALID;
    if (n == 0 || n > MAXN) return ELIPS_BLS_ERR_INVALID;

    /* Distinct messages, or the basic scheme is broken. Comparing the messages
     * themselves rather than a hash of them: n is small, and a hash comparison
     * would trade a real check for a probabilistic one to save nothing. */
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++)
            if (msg_lens[i] == msg_lens[j] &&
                memcmp(msgs[i], msgs[j], msg_lens[i]) == 0)
                return ELIPS_BLS_ERR_DUP_MESSAGE;

    /* Slot 0 is the generator's, filled by pairing_check. One set of arrays,
     * not two: see the note there about WebAssembly's 64 KB stack. */
    ep_t  P[MAXN + 1];
    ep2_t Q[MAXN + 1];
    int rc = read_sig(&Q[0], sig);
    if (rc != ELIPS_BLS_OK) return rc;

    for (size_t i = 0; i < n; i++) {
        rc = read_pk(&P[i + 1], pks + i * ELIPS_BLS_PK_BYTES);
        if (rc != ELIPS_BLS_OK) return rc;
        if (elips_hash_to_g2(&Q[i + 1], msgs[i], msg_lens[i],
                             (const uint8_t *)DST_SIG, DST_SIG_LEN) != 0)
            return ELIPS_BLS_ERR_INVALID;
    }

    return pairing_check(P, Q, n);
}

int elips_bls_fast_aggregate_verify(const uint8_t *pks,
                                    const uint8_t *pops, size_t n,
                                    const uint8_t *msg, size_t msg_len,
                                    const uint8_t sig[ELIPS_BLS_SIG_BYTES])
{
    if (pks == NULL || pops == NULL || sig == NULL) return ELIPS_BLS_ERR_INVALID;
    if (n == 0) return ELIPS_BLS_ERR_INVALID;

    /* The proofs are checked FIRST and unconditionally. Without them, summing
     * public keys over a shared message is forgeable; see the header. */
    /* Slot 1 accumulates the sum of the keys directly, so there is no separate
     * accumulator to copy out of afterwards. */
    ep_t  P[2];
    ep2_t Q[2];
    ep_t  one_pk;
    for (size_t i = 0; i < n; i++) {
        const uint8_t *pk = pks + i * ELIPS_BLS_PK_BYTES;
        int prc = elips_bls_pop_verify(pk, pops + i * ELIPS_BLS_POP_BYTES);
        if (prc != ELIPS_BLS_OK) return prc;

        prc = read_pk(&one_pk, pk);
        if (prc != ELIPS_BLS_OK) return prc;
        if (i == 0) ep_copy(&P[1], &one_pk);
        else        ep_add(&P[1], &P[1], &one_pk);
    }
    if (ep_is_infinity(&P[1])) return ELIPS_BLS_ERR_BAD_KEY;
    int rc = read_sig(&Q[0], sig);
    if (rc != ELIPS_BLS_OK) return rc;
    if (elips_hash_to_g2(&Q[1], msg, msg_len,
                         (const uint8_t *)DST_SIG, DST_SIG_LEN) != 0)
        return ELIPS_BLS_ERR_INVALID;

    return pairing_check(P, Q, 1);
}

/* ------------------------------------------------ proof of possession ---- */

int elips_bls_pop_prove(uint8_t proof[ELIPS_BLS_POP_BYTES],
                        const uint8_t sk[ELIPS_BLS_SK_BYTES])
{
    if (proof == NULL || sk == NULL) return ELIPS_BLS_ERR_INVALID;
    uint8_t pk[ELIPS_BLS_PK_BYTES];
    int rc = elips_bls_sk_to_pk(pk, sk);
    if (rc != ELIPS_BLS_OK) return rc;
    /* Signed under BLS_POP_, a different tag from the BLS_SIG_ used for
     * messages, so a proof can never be replayed as a signature. */
    return core_sign(proof, sk, pk, sizeof pk, DST_POP, DST_POP_LEN);
}

int elips_bls_pop_verify(const uint8_t pk[ELIPS_BLS_PK_BYTES],
                         const uint8_t proof[ELIPS_BLS_POP_BYTES])
{
    if (pk == NULL || proof == NULL) return ELIPS_BLS_ERR_INVALID;
    return core_verify(pk, pk, ELIPS_BLS_PK_BYTES, proof, DST_POP, DST_POP_LEN);
}

const char *elips_bls_strerror(int code)
{
    switch (code) {
    case ELIPS_BLS_OK:                return "ok";
    case ELIPS_BLS_ERR_INVALID:       return "malformed or out-of-range input";
    case ELIPS_BLS_ERR_BAD_KEY:       return "public key is infinity or not in G1";
    case ELIPS_BLS_ERR_BAD_SIG:       return "signature does not decode or is not in G2";
    case ELIPS_BLS_ERR_VERIFY:        return "signature does not verify";
    case ELIPS_BLS_ERR_RANDOM:        return "the system entropy source failed";
    case ELIPS_BLS_ERR_DUP_MESSAGE:   return "aggregate verify needs distinct messages";
    default:                          return "unknown error";
    }
}
