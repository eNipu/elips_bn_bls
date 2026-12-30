/*
 * KSS16 generator verification + KAT production (build-time tool, not shipped).
 *
 * G1 and the twist point G2' are searched here in C (a pure-Python Fp2 sqrt
 * search is far too slow), everything is verified with the library's own
 * arithmetic, the pairing is computed and bilinearity checked numerically,
 * and the results are written to
 *   - test/kat/pairing_kss16.vec   (KAT for the test suite)
 *   - /tmp/kss16_gens.txt           (C constants, Montgomery form, to paste
 *                                    into include/elips/kss16_params.h)
 *
 * KSS16 curve: E/Fp: y^2 = x^3 + x (a = 1, j = 1728, CM disc -4), NOT of
 * the short Weierstrass form y^2 = x^3 + b the BLS/BN template assumes.  The
 * group law below therefore uses the general a != 0 formulas (add with a-term,
 * 3x^2 + a), written directly over Fp and Fp2 here; the pairing layer
 * (src/pairing/kss16_pairing.c) has its own ep16 group law over Fp16.
 *
 * G2 construction (see BILINEARITY.md):
 *   Because k = 16 and j = 1728 (quartic twists, d = 4), the twist containing
 *   G2 lives over Fp^(16/4) = Fp4 = Fp[v]/(v^4 - 2) (v = w^4), specifically
 *   E'(Fp4): y^2 = x^3 + v^-1 x (v^-1 = 1/2 v^3), embedded into E(Fp16) via
 *   psi(x, y) = (x w^2, y w^3) onto ker(pi - [p]) <= E(Fp16)[r].  Here find_g2
 *   constructs G2 directly in E(Fp16) via the Frobenius projector
 *   (pi - 1)([#E(Fp16)/r^2] S), which lands on that twist subspace.
 *
 * Build (from the repo root):
 *   cc -O2 -DELIPS_CURVE_KSS16 -Iinclude -Isrc \
 *      tools/kss16_gen.c src/arith/fp.c src/arith/fp16.c \
 *      src/pairing/kss16_pairing.c src/util/random.c \
 *      src/util/sysrand.c -lgmp -o /tmp/kss16_gen
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "elips/kss16_pairing.h"
#include "elips/random.h"

/* --- small helpers --------------------------------------------------------- */

static void fp_mont_small(fp_t r, limb_t v)
{
    fp_set_zero(r);
    r[0] = v;
    fp_mul(r, r, FP_R2);         /* v * R^2 * R^-1 = v*R, Montgomery form */
}

/* sqrt in Fp: p = 5 mod 8, r = a^((p+3)/8); if r^2 = -a then r *= 2^((p-1)/4). */
static int fp_sqrt5(fp_t r, const fp_t a)
{
    limb_t e[FP_LIMBS], pm[FP_LIMBS];
    memcpy(pm, FP_MODULUS, sizeof pm);
    limb_t carry = 3;
    for (int i = 0; i < FP_LIMBS; i++) {   /* pm = p + 3 */
        limb_t t = pm[i] + carry;
        carry = (t < pm[i]) ? 1 : 0;
        pm[i] = t;
    }
    for (int i = 0; i < FP_LIMBS; i++) {   /* e = (p+3)/8 */
        limb_t lo = (i + 1 < FP_LIMBS) ? pm[i + 1] : 0;
        e[i] = (pm[i] >> 3) | (lo << 61);
    }
    fp_t r1, r2, neg_a;
    fp_exp(r1, a, e, FP_BITS);
    fp_sqr(r2, r1);
    fp_neg(neg_a, a);
    if (fp_eq(r2, a)) { fp_copy(r, r1); return 1; }
    if (!fp_eq(r2, neg_a)) return 0;
    /* r *= 2^((p-1)/4) */
    memcpy(pm, FP_MODULUS, sizeof pm);
    pm[0] -= 1;                              /* p - 1, p odd: no borrow */
    limb_t e2[FP_LIMBS];
    for (int i = 0; i < FP_LIMBS; i++) {
        limb_t lo = (i + 1 < FP_LIMBS) ? pm[i + 1] : 0;
        e2[i] = (pm[i] >> 2) | (lo << 62);
    }
    fp_t c2, cc;
    fp_mont_small(c2, 2);
    fp_exp(cc, c2, e2, FP_BITS);
    fp_mul(r, r1, cc);
    return 1;
}

/* --- generic wide-integer helpers (plain little-endian limbs) ---------------
 * Used only for the cofactors h1, h2, which are public curve parameters. */

#define WL 16   /* wide limb count: enough for p^2 (678 bits -> 11 limbs) */

static int w_is_zero(const limb_t *a, int n)
{
    for (int i = 0; i < n; i++) if (a[i]) return 0;
    return 1;
}

static int w_cmp(const limb_t *a, const limb_t *b, int n)
{
    for (int i = n - 1; i >= 0; i--)
        if (a[i] != b[i]) return a[i] > b[i] ? 1 : -1;
    return 0;
}

/* r = a - b (a >= b), n limbs. */
static void w_sub(limb_t *r, const limb_t *a, const limb_t *b, int n)
{
    limb_t borrow = 0;
    for (int i = 0; i < n; i++) {
        limb_t s = b[i] + borrow;
        limb_t nv = a[i] - s;
        borrow = (a[i] < s) ? 1 : 0;
        r[i] = nv;
    }
}

/* r = a + b, n limbs (carry dropped; callers size generously). */
static void w_add(limb_t *r, const limb_t *a, const limb_t *b, int n)
{
    limb_t carry = 0;
    for (int i = 0; i < n; i++) {
        limb_t s = a[i] + b[i];
        limb_t c1 = (s < a[i]);
        limb_t s2 = s + carry;
        carry = c1 | (s2 < s);
        r[i] = s2;
    }
}

/* r = a * b, n limbs each, 2n limbs out. */
static void w_mul(limb_t *r, const limb_t *a, const limb_t *b, int n)
{
    memset(r, 0, 2 * n * sizeof(limb_t));
    for (int i = 0; i < n; i++) {
        unsigned __int128 c = 0;
        for (int j = 0; j < n; j++) {
            unsigned __int128 s = (unsigned __int128)a[i] * b[j] + r[i + j] + (limb_t)c;
            r[i + j] = (limb_t)s;
            c = s >> 64;
        }
        r[i + n] += (limb_t)c;
    }
}

/* Highest set bit: returns bit length of an n-limb value (n*64 if all-ones
 * beyond n is impossible; scans only within the n limbs).  b starts at n*64 and
 * indexes limb b>>6 only when b < n*64... to stay in bounds use b-1 < n*64. */
static int w_bits(const limb_t *a, int n)
{
    int b = n * 64;
    while (b > 0 && !((a[(b - 1) >> 6] >> ((b - 1) & 63)) & 1)) b--;
    return b > 0 ? b : 1;
}
static void w_mul_ww(limb_t *r, const limb_t *a, int an, const limb_t *b, int bn)
{
    for (int i = 0; i < an; i++) {
        unsigned __int128 c = 0;
        for (int j = 0; j < bn; j++) {
            unsigned __int128 s = (unsigned __int128)a[i] * b[j] + r[i + j] + c;
            r[i + j] = (limb_t)s;
            c = s >> 64;
        }
        /* fold the remaining carry into the tail */
        int k = i + bn;
        while (c && k < an + bn) {
            unsigned __int128 s = (unsigned __int128)r[k] + c;
            r[k] = (limb_t)s;
            c = s >> 64;
            k++;
        }
    }
}

/* q = a / b, rem = a % b, both n limbs wide (b non-zero).  Bit-by-bit restoring
 * division; operands here are public, speed irrelevant.
 * NOTE: the shift-in of rem must carry from LOW limbs to HIGH limbs, so the
 * inner loop runs j = 0 .. n-1 (not the other way). */
static void w_div(limb_t *q, limb_t *rem, const limb_t *a, const limb_t *b, int n)
{
    memset(q, 0, n * sizeof(limb_t));
    memset(rem, 0, n * sizeof(limb_t));
    for (int i = n * 64 - 1; i >= 0; i--) {
        limb_t bit = (a[i >> 6] >> (i & 63)) & 1;
        limb_t c = 0;
        for (int j = 0; j < n; j++) {        /* rem <<= 1, carry low -> high */
            limb_t nc = rem[j] >> 63;
            rem[j] = (rem[j] << 1) | c;
            c = nc;
        }
        rem[0] |= bit;
        if (w_cmp(rem, b, n) >= 0) {
            w_sub(rem, rem, b, n);
            q[i >> 6] |= (limb_t)1 << (i & 63);
        }
    }
}

/* --- cofactors -------------------------------------------------------------- */

/* h1 = (p + 1 - t) / r, as plain limbs (r 263 bits, h1 76 bits). */
static void cofactor_h1(limb_t *h1, int *h1bits)
{
    limb_t num[WL], r[WL], q[WL], rem[WL], tr[WL];
    memset(num, 0, sizeof num);
    memset(r, 0, sizeof r);
    memset(tr, 0, sizeof tr);
    memcpy(num, FP_MODULUS, sizeof(fp_t));
    num[0] += 1;                                    /* p + 1 */
    for (int i = 0; i < (ELIPS_ORDER_BITS + 63) / 64; i++) r[i] = ELIPS_ORDER[i];
    for (int i = 0; i < (ELIPS_TRACE_BITS + 63) / 64; i++) tr[i] = ELIPS_TRACE[i];
    w_sub(num, num, tr, WL);                        /* p + 1 - t */
    w_div(q, rem, num, r, WL);
    if (!w_is_zero(rem, WL)) { fprintf(stderr, "h1 division not exact\n"); exit(1); }
    memset(h1, 0, WL * sizeof(limb_t));
    memcpy(h1, q, sizeof q);
    *h1bits = w_bits(h1, WL);
}

/* Historical note: an Fp2 twist cannot hold G2 for k = 16 (16/4 = 4, so the
 * order-r quartic twist lives over Fp4, where r | p^4 + 1 + s4; over Fp2 only
 * the untwisted trace t2 has r | p^2 + 1 - t2, which is G1).  Kept unused;
 * find_g2 below uses the E(Fp16) Frobenius projector directly. */
static limb_t twist_h2[WL];
static int    twist_h2bits;

/* q = a / b, rem = a % b for 2WL-limb a and WL-limb b (b promoted). */
/* q = a / b, rem = a % b: a is 2*WL limbs, b is wn limbs (wn <= WL; b is a
 * short array such as FP_MODULUS[6], so only wn limbs are copied).  The loop
 * runs over exactly 2*WL*64 bits -- a is always a full 2*WL-limb value here. */
static void w_div_wide(limb_t *q, limb_t *rem, const limb_t *a, const limb_t *b, int wn)
{
    limb_t r2[2 * WL];
    memset(q, 0, 2 * WL * sizeof(limb_t));
    memset(rem, 0, 2 * WL * sizeof(limb_t));
    memset(r2, 0, sizeof r2);
    memcpy(r2, b, wn * sizeof(limb_t));
    for (int i = 2 * WL * 64 - 1; i >= 0; i--) {
        limb_t bit = (a[i >> 6] >> (i & 63)) & 1;
        limb_t c = 0;
        for (int j = 0; j < 2 * WL; j++) {   /* rem <<= 1, carry low -> high */
            limb_t nc = rem[j] >> 63;
            rem[j] = (rem[j] << 1) | c;
            c = nc;
        }
        rem[0] |= bit;
        if (w_cmp(rem, r2, 2 * WL) >= 0) {
            w_sub(rem, rem, r2, 2 * WL);
            q[i >> 6] |= (limb_t)1 << (i & 63);
        }
    }
}

/* n = base - t' or base + t' for a possibly-negative t' given as |t'| plus a
 * sign; the true group order p^2+1-t' is always positive, and each candidate
 * is only accepted when it divides by r exactly. */
static void cand_n(limb_t *nn, const limb_t *base, const limb_t *tv, int neg)
{
    if (!neg) w_sub(nn, base, tv, 2 * WL);
    else      w_add(nn, base, tv, 2 * WL);
}

static void __attribute__((unused)) cofactor_h2(void)
{
    limb_t p[WL], t[WL], p2[2 * WL], t2[2 * WL], s2sq[2 * WL], r[WL];
    memset(p, 0, sizeof p);  memcpy(p, FP_MODULUS, sizeof(fp_t));
    memset(t, 0, sizeof t);
    for (int i = 0; i < (ELIPS_TRACE_BITS + 63) / 64; i++) t[i] = ELIPS_TRACE[i];
    memset(r, 0, sizeof r);
    for (int i = 0; i < (ELIPS_ORDER_BITS + 63) / 64; i++) r[i] = ELIPS_ORDER[i];

    w_mul(p2, p, p, WL);            /* p^2, 2WL limbs */
    w_mul(t2, t, t, WL);            /* t^2, 2WL limbs */
    /* The trace over Fp2 is t2 = t^2 - 2p, and the CM quantity for the twist
     * is 4 p^2 - t2^2 (with t2, NOT t).  s2 = sqrt(4p^2 - t2^2); only s2 mod p
     * is needed because the six candidate traces are formed over the integers
     * and then reduced. */
    limb_t t2v[2 * WL];              /* t2 = t^2 - 2p, 2WL limbs */
    memcpy(t2v, t2, sizeof t2v);
    limb_t twop[WL]; memset(twop, 0, sizeof twop); twop[0] = 2;
    limb_t p2p[2 * WL]; w_mul(p2p, p, twop, WL);   /* 2p (w_mul writes 2n limbs) */
    w_sub(t2v, t2v, p2p, 2 * WL);
    limb_t t22[4 * WL]; w_mul(t22, t2v, t2v, 2 * WL);  /* t2^2 (w_mul writes 4*WL limbs) */
    /* s2sq = 4 p^2 - t2^2, reduced mod p (only s2 mod p is needed) */
    limb_t fourp2[2 * WL];
    memset(fourp2, 0, sizeof fourp2);
    limb_t c = 0;
    for (int i = 0; i < 2 * WL; i++) { fourp2[i] = p2[i] << 2 | c; c = p2[i] >> 62; }
    w_sub(s2sq, fourp2, t22, 2 * WL);
    limb_t pm2[2 * WL], q2[2 * WL], rem2[2 * WL];
    memset(pm2, 0, sizeof pm2);
    memcpy(pm2, FP_MODULUS, sizeof(fp_t));
    w_div_wide(q2, rem2, s2sq, FP_MODULUS, FP_LIMBS);   /* FP_MODULUS is [6], not [WL] */
    fp_t s2m, s2r;
    fp_from_limbs(s2m, rem2);
    if (!fp_sqrt5(s2r, s2m)) { fprintf(stderr, "4p^2-t2^2 not a square mod p\n"); exit(1); }
    limb_t s2p[WL];
    memset(s2p, 0, sizeof s2p);
    fp_to_limbs(s2p, s2r);

    limb_t two[WL]; memset(two, 0, sizeof two); two[0] = 2;
    limb_t twos2[2 * WL]; w_mul(twos2, two, s2p, WL);  /* writes 2*WL limbs: OK */
    /* All six candidates below use t2 = t^2 - 2p, the Fp2 trace, not t. */
    memcpy(t2, t2v, 2 * WL * sizeof(limb_t));
    limb_t base[2 * WL];           /* p^2 + 1 */
    memcpy(base, p2, sizeof p2);
    base[0] += 1;

    /* The six CM candidates for the twist trace t' are
     *   t2, -t2, (t2+2s2)/2, (t2-2s2)/2, (-t2+2s2)/2, (-t2-2s2)/2.
     * For each, n = p^2+1-t' (always positive for the true trace) is computed
     * with sign handling, and the first candidate with r | n wins. */
    limb_t cands[6][2 * WL];
    int k = 0;
    /* 0: t2 */       { limb_t nn[2 * WL]; cand_n(nn, base, t2, 0); memcpy(cands[k++], nn, sizeof nn); }
    /* 1: -t2 */     { limb_t nn[2 * WL]; cand_n(nn, base, t2, 1); memcpy(cands[k++], nn, sizeof nn); }
    /* 2: (t2+2s2)/2 */
    { limb_t tv[2 * WL]; w_add(tv, t2, twos2, 2 * WL);
      for (int i = 0; i < 2 * WL; i++) { limb_t lo = (i + 1 < 2 * WL) ? tv[i + 1] : 0; tv[i] = (tv[i] >> 1) | (lo << 63); }
      limb_t nn[2 * WL]; cand_n(nn, base, tv, 0); memcpy(cands[k++], nn, sizeof nn); }
    /* 3: (t2-2s2)/2, sign depends on comparison */
    { int neg = (w_cmp(t2, twos2, 2 * WL) < 0);
      limb_t tv[2 * WL];
      if (!neg) w_sub(tv, t2, twos2, 2 * WL); else w_sub(tv, twos2, t2, 2 * WL);
      for (int i = 0; i < 2 * WL; i++) { limb_t lo = (i + 1 < 2 * WL) ? tv[i + 1] : 0; tv[i] = (tv[i] >> 1) | (lo << 63); }
      limb_t nn[2 * WL]; cand_n(nn, base, tv, neg); memcpy(cands[k++], nn, sizeof nn); }
    /* 4: (-t2+2s2)/2 */
    { int neg = (w_cmp(twos2, t2, 2 * WL) < 0);
      limb_t tv[2 * WL];
      if (!neg) w_sub(tv, twos2, t2, 2 * WL); else w_sub(tv, t2, twos2, 2 * WL);
      for (int i = 0; i < 2 * WL; i++) { limb_t lo = (i + 1 < 2 * WL) ? tv[i + 1] : 0; tv[i] = (tv[i] >> 1) | (lo << 63); }
      limb_t nn[2 * WL]; cand_n(nn, base, tv, neg); memcpy(cands[k++], nn, sizeof nn); }
    /* 5: (-t2-2s2)/2 = -(t2+2s2)/2 */
    { limb_t tv[2 * WL]; w_add(tv, t2, twos2, 2 * WL);
      for (int i = 0; i < 2 * WL; i++) { limb_t lo = (i + 1 < 2 * WL) ? tv[i + 1] : 0; tv[i] = (tv[i] >> 1) | (lo << 63); }
      limb_t nn[2 * WL]; cand_n(nn, base, tv, 1); memcpy(cands[k++], nn, sizeof nn); }

    int found = -1;
    for (int i = 0; i < 6; i++) {
        limb_t qq[2 * WL], rr[2 * WL];
        w_div_wide(qq, rr, cands[i], r, (ELIPS_ORDER_BITS + 63) / 64);
        if (w_is_zero(rr, 2 * WL)) {
            found = i;
            memset(twist_h2, 0, sizeof twist_h2);
            memcpy(twist_h2, qq, WL * sizeof(limb_t));
            break;
        }
    }
    if (found < 0) { fprintf(stderr, "no twist trace candidate divisible by r\n"); exit(1); }
    fprintf(stderr, "twist trace candidate #%d works, h2 %d bits\n", found,
            w_bits(twist_h2, WL));
    twist_h2bits = w_bits(twist_h2, WL);
}

/* --- Fp2 arithmetic, u^2 = 2 (tool only) ------------------------------------ */

static void f2_mul(fp_t r0, fp_t r1, const fp_t a0, const fp_t a1,
                   const fp_t b0, const fp_t b1)
{
    fp_t m00, m11, m01, m10, two;
    fp_mul(m00, a0, b0);
    fp_mul(m11, a1, b1);
    fp_mul(m01, a0, b1);
    fp_mul(m10, a1, b0);
    fp_mont_small(two, 2);
    fp_mul(m11, m11, two);
    fp_add(r0, m00, m11);
    fp_add(r1, m01, m10);
}

static void f2_sqr(fp_t r0, fp_t r1, const fp_t a0, const fp_t a1)
{
    fp_t t0, t1, two;
    fp_sqr(t0, a0);
    fp_sqr(t1, a1);
    fp_mont_small(two, 2);
    fp_mul(t1, t1, two);
    fp_add(r0, t0, t1);
    fp_mul(r1, a0, a1);
    fp_add(r1, r1, r1);
}

static void f2_add(fp_t r0, fp_t r1, const fp_t a0, const fp_t a1,
                   const fp_t b0, const fp_t b1)
{
    fp_add(r0, a0, b0);
    fp_add(r1, a1, b1);
}

static void f2_sub(fp_t r0, fp_t r1, const fp_t a0, const fp_t a1,
                   const fp_t b0, const fp_t b1)
{
    fp_sub(r0, a0, b0);
    fp_sub(r1, a1, b1);
}

static void f2_inv(fp_t r0, fp_t r1, const fp_t a0, const fp_t a1)
{
    fp_t n0, n1, d, di, two;
    fp_sqr(n0, a0);
    fp_sqr(n1, a1);
    fp_mont_small(two, 2);
    fp_mul(n1, n1, two);
    fp_sub(d, n0, n1);              /* a0^2 - 2 a1^2 */
    fp_inv(di, d);
    fp_mul(r0, a0, di);
    fp_mul(r1, a1, di);
    fp_neg(r1, r1);
}

static void f2_exp(fp_t r0, fp_t r1, const fp_t a0, const fp_t a1,
                   const limb_t *e, int ebits)
{
    /* left-to-right square-and-multiply: only ebits squarings, no squaring
     * after the last bit.  ebits may exceed 64*FP_LIMBS (wide exponents here)
     * -- the caller passes the true bit length. */
    int top = ebits - 1;
    while (top >= 0 && ((e[top >> 6] >> (top & 63)) & 1) == 0) top--;
    if (top < 0) { fp_set_one(r0); fp_set_zero(r1); return; }
    fp_t acc0, acc1;
    fp_copy(acc0, a0); fp_copy(acc1, a1);
    for (int i = top - 1; i >= 0; i--) {
        fp_t t0, t1;
        f2_sqr(t0, t1, acc0, acc1);
        fp_copy(acc0, t0); fp_copy(acc1, t1);
        if ((e[i >> 6] >> (i & 63)) & 1) {
            f2_mul(t0, t1, acc0, acc1, a0, a1);
            fp_copy(acc0, t0); fp_copy(acc1, t1);
        }
    }
    fp_copy(r0, acc0); fp_copy(r1, acc1);
}

/* Tonelli-Shanks in Fp2* (order p^2-1, 2-adic valuation >= 4 since p = 5 mod 8).
 * Non-residue: u itself (N(u) = -2, and -1 is a residue since p = 1 mod 4 while
 * 2 is not, so -2 is a non-residue). */
static int f2_is_square(const fp_t a0, const fp_t a1)
{
    fp_t n, t, two;
    fp_sqr(n, a0);
    fp_sqr(t, a1);
    fp_mont_small(two, 2);
    fp_mul(t, t, two);
    fp_sub(n, n, t);
    fp_t s;
    return fp_sqrt5(s, n);
}

/* Fp2 square root via the exponent (p^2+1)/4: since p = 5 mod 8 we have
 * p^2 = 1 mod 8 but p^2 = 9 mod 16, so p^2+1 = 10 mod 16 and (p^2+1)/4 is NOT
 * an integer in the 2-adic sense... it is: p^2+1 = 2 mod 4?  p^2 = 9 mod 16 =>
 * p^2+1 = 10 mod 16 => (p^2+1)/2 = 5 mod 8, odd.  So (p^2+1)/4 is not integral.
 * Instead use the direct formula for p = 5 mod 8 in Fp2: a^((p^2+3)/8) works
 * when a^((p^2-1)/2) = 1 (a is a square).  p^2+3 = 12 mod 16 => (p^2+3)/8 not
 * integral either.  The clean route for p = 1 mod 4, p = 5 mod 8 in Fp2:
 * write the norm n = N(a) = a^(p+1), a square in Fp (checked by f2_is_square);
 * sqrt in Fp2 then follows from sqrt(n) in Fp and the Fp2 structure:
 *   if a = x (in Fp): root is sqrt(x) in Fp.
 *   general: use Tonelli-Shanks with S = 3 (v2(p^2-1) = 3), which the loop below
 *   handles generically.  z = u is a non-residue because N(u) = -2 and, with
 *   p = 1 mod 4 (-1 a residue) and 2 a non-residue (p = 5 mod 8), -2 is a
 *   non-residue in Fp, hence u is a non-residue in Fp2. */
static __attribute__((unused)) int f2_sqrt(fp_t rout0, fp_t rout1, const fp_t a0, const fp_t a1)
{
    if (!f2_is_square(a0, a1)) return 0;
    limb_t pm[6], p2[12], nn[12];
    memcpy(pm, FP_MODULUS, sizeof pm);
    memset(p2, 0, sizeof p2);
    for (int i = 0; i < 6; i++) {
        unsigned __int128 c = 0;
        for (int j = 0; j < 6; j++) {
            unsigned __int128 s = (unsigned __int128)pm[i] * pm[j] + p2[i + j] + (limb_t)c;
            p2[i + j] = (limb_t)s;
            c = s >> 64;
        }
        p2[i + 6] += (limb_t)c;
    }
    /* nn = p^2 - 1 */
    memcpy(nn, p2, sizeof nn);
    nn[0] -= 1;
    memcpy(nn, p2, sizeof nn); nn[0] -= 1;
    int S = 0;
    while (((nn[S>>6] >> (S&63)) & 1) == 0) S++;
    int nn_bits = 12 * 64;   /* nn is 12 limbs; do NOT size by WL (16) -- that read past the array */
    while (nn_bits > 0 && ((nn[(nn_bits-1)>>6] >> ((nn_bits-1)&63)) & 1) == 0) nn_bits--;
    int Tbits = nn_bits - S;
    limb_t T[12];
    memset(T, 0, sizeof T);
    for (int i = 0; i < Tbits; i++) {
        if ((nn[(i + S) >> 6] >> ((i + S) & 63)) & 1)
            T[i >> 6] |= (limb_t)1 << (i & 63);
    }
    /* z = non-residue = u = (0,1) in Fp2; z^Q in wide arithmetic is done via f2_exp */
    fp_t zr0, zr1, zQ0, zQ1;
    fp_set_zero(zr0); fp_set_one(zr1);
    f2_exp(zQ0, zQ1, zr0, zr1, T, Tbits);
    /* c = z^Q */
    fp_t c0, c1; fp_copy(c0, zQ0); fp_copy(c1, zQ1);
    /* r = a^((T+1)/2) */
    limb_t Tp1[12]; memcpy(Tp1, T, sizeof Tp1); Tp1[0] += 1;
    /* (T+1)/2: T is odd, so T+1 even */
    for (int i = 0; i < 12; i++) { limb_t lo = (i + 1 < 12) ? Tp1[i + 1] : 0; Tp1[i] = (Tp1[i] >> 1) | (lo << 63); }
    fp_t r0, r1;
    f2_exp(r0, r1, a0, a1, Tp1, Tbits + 1);
    /* t = a^T */
    fp_t t0, t1;
    f2_exp(t0, t1, a0, a1, T, Tbits);
    /* loop */
    for (;;) {
        if (fp_is_zero(t0) && fp_is_zero(t1)) { fp_set_zero(rout0); fp_set_zero(rout1); return 1; }
        fp_t one0, one1; fp_set_one(one0); fp_set_zero(one1);
        if (fp_eq(t0, one0) && fp_eq(t1, one1)) { fp_copy(rout0, r0); fp_copy(rout1, r1); return 1; }
        /* find least i, 0 < i < S, with t^(2^i) = 1 */
        fp_t tt0, tt1; fp_copy(tt0, t0); fp_copy(tt1, t1);
        int i;
        for (i = 1; i < S; i++) {
            fp_t u0, u1; f2_sqr(u0, u1, tt0, tt1); fp_copy(tt0, u0); fp_copy(tt1, u1);
            if (fp_eq(tt0, one0) && fp_eq(tt1, one1)) break;
        }
        if (i >= S) return 0;   /* not a residue after all */
        /* b = c^(2^(S-i-1)) */
        fp_t b0, b1; fp_copy(b0, c0); fp_copy(b1, c1);
        for (int j = 0; j < S - i - 1; j++) { fp_t u0, u1; f2_sqr(u0, u1, b0, b1); fp_copy(b0, u0); fp_copy(b1, u1); }
        /* r = r*b */
        fp_t nr0, nr1; f2_mul(nr0, nr1, r0, r1, b0, b1); fp_copy(r0, nr0); fp_copy(r1, nr1);
        /* t = t * b^2 */
        fp_t bb0, bb1; f2_sqr(bb0, bb1, b0, b1);
        fp_t nt0, nt1; f2_mul(nt0, nt1, t0, t1, bb0, bb1); fp_copy(t0, nt0); fp_copy(t1, nt1);
        /* c = b^2 */
        fp_copy(c0, bb0); fp_copy(c1, bb1);
        S = i;
    }
}

/* --- affine EC over Fp (y^2 = x^3 + x, a = 1 on KSS16) -------------------- */

/* a = 1 in Montgomery form, built once at startup. */
static fp_t EC1_A;
static int ec1_a_ready = 0;
static void ec1_init(void)
{
    if (ec1_a_ready) return;
    fp_set_zero(EC1_A); EC1_A[0] = 1; fp_mul(EC1_A, EC1_A, FP_R2);
    ec1_a_ready = 1;
}

typedef struct { fp_t x, y; int inf; } pt1_t;

static void ec1_add(pt1_t *r, const pt1_t *p, const pt1_t *q)
{
    ec1_init();
    if (p->inf) { *r = *q; return; }
    if (q->inf) { *r = *p; return; }
    fp_t lam, xr, yr, dx, dy, x20, num, den, din;
    if (fp_eq(p->x, q->x)) {
        fp_add(dy, p->y, q->y);
        if (fp_is_zero(dy)) { r->inf = 1; return; }
        /* dbl: lam = (3 x^2 + a) / (2 y), a = 1 */
        fp_sqr(x20, p->x);
        fp_t three; fp_mont_small(three, 3);
        fp_mul(num, x20, three);
        fp_add(num, num, EC1_A);
        fp_t two; fp_mont_small(two, 2);
        fp_mul(den, p->y, two);
        fp_inv(din, den);
        fp_mul(lam, num, din);
    } else {
        fp_sub(dx, q->x, p->x);
        fp_sub(dy, q->y, p->y);
        fp_inv(din, dx);
        fp_mul(lam, dy, din);
    }
    fp_sqr(xr, lam); fp_sub(xr, xr, p->x); fp_sub(xr, xr, q->x);
    fp_sub(yr, p->x, xr); fp_mul(yr, yr, lam); fp_sub(yr, yr, p->y);
    fp_copy(r->x, xr); fp_copy(r->y, yr); r->inf = 0;
}

static void ec1_mul(pt1_t *r, const pt1_t *p, const limb_t *k, int kbits)
{
    pt1_t acc = { {0}, {0}, 1 }, t;
    for (int i = kbits - 1; i >= 0; i--) {
        ec1_add(&t, &acc, &acc);
        acc = t;
        if ((k[i >> 6] >> (i & 63)) & 1) {
            ec1_add(&t, &acc, p);
            acc = t;
        }
    }
    *r = acc;
}

static int ec1_on_curve(const pt1_t *p)
{
    ec1_init();
    if (p->inf) return 1;
    fp_t l, r, ax;
    fp_sqr(l, p->y);
    fp_sqr(r, p->x); fp_mul(r, r, p->x);   /* x^3 */
    fp_mul(ax, p->x, EC1_A);
    fp_add(r, r, ax);                     /* x^3 + x */
    return fp_eq(l, r);
}

/* Fp2 point on E': y^2 = x^3 + u x */
typedef struct { fp_t x0, x1, y0, y1; int inf; } ec2_pt;

static void ec2_add(ec2_pt *r, const ec2_pt *p, const ec2_pt *q)
{
    if (p->inf) { *r = *q; return; }
    if (q->inf) { *r = *p; return; }
    fp_t lam0, lam1, xr0, xr1, yr0, yr1;
    int same_x = fp_eq(p->x0, q->x0) && fp_eq(p->x1, q->x1);
    if (same_x) {
        fp_t s0, s1;
        f2_add(s0, s1, p->y0, p->y1, q->y0, q->y1);
        if (fp_is_zero(s0) && fp_is_zero(s1)) { r->inf = 1; return; }
        /* doubling: lam = (3 x^2 + u) / (2 y) */
        fp_t x20, x21, num0, num1, den0, den1, din0, din1, three, zero;
        f2_sqr(x20, x21, p->x0, p->x1);
        fp_mont_small(three, 3);
        fp_set_zero(zero);
        f2_mul(num0, num1, x20, x21, three, zero);
        fp_t u0, u1; fp_set_zero(u0); fp_set_one(u1);
        f2_add(num0, num1, num0, num1, u0, u1);
        fp_t two; fp_mont_small(two, 2);
        f2_mul(den0, den1, p->y0, p->y1, two, zero);
        f2_inv(din0, din1, den0, den1);
        f2_mul(lam0, lam1, num0, num1, din0, din1);
    } else {
        fp_t dx0, dx1, dy0, dy1, din0, din1;
        f2_sub(dx0, dx1, q->x0, q->x1, p->x0, p->x1);
        f2_sub(dy0, dy1, q->y0, q->y1, p->y0, p->y1);
        f2_inv(din0, din1, dx0, dx1);
        f2_mul(lam0, lam1, dy0, dy1, din0, din1);
    }
    /* xr = lam^2 - x_p - x_q ; yr = lam (x_p - xr) - y_p */
    fp_t l20, l21;
    f2_sqr(l20, l21, lam0, lam1);
    f2_sub(xr0, xr1, l20, l21, p->x0, p->x1);
    f2_sub(xr0, xr1, xr0, xr1, q->x0, q->x1);
    fp_t t0, t1;
    f2_sub(t0, t1, p->x0, p->x1, xr0, xr1);
    f2_mul(yr0, yr1, lam0, lam1, t0, t1);
    f2_sub(yr0, yr1, yr0, yr1, p->y0, p->y1);
    fp_copy(r->x0, xr0); fp_copy(r->x1, xr1); fp_copy(r->y0, yr0); fp_copy(r->y1, yr1); r->inf = 0;
}

static __attribute__((unused)) void ec2_mul(ec2_pt *r, const ec2_pt *p, const limb_t *k, int kbits)
{
    ec2_pt acc = { {0}, {0}, {0}, {0}, 1 }, t;
    for (int i = kbits - 1; i >= 0; i--) {
        ec2_add(&t, &acc, &acc);
        acc = t;
        if ((k[i >> 6] >> (i & 63)) & 1) {
            ec2_add(&t, &acc, p);
            acc = t;
        }
    }
    *r = acc;
}

/* --- Fp16 embedding helpers --------------------------------------------------- */

static __attribute__((unused)) void fp16_from_fp2(fp16_t r, const fp_t c0, const fp_t c1)
{
    fp16_set_zero(r);
    fp_copy(r[0], c0);
    fp_copy(r[8], c1);
}

/* --- generator search ------------------------------------------------------- */

static int find_g1(pt1_t *g)
{
    limb_t h1[WL];
    int h1bits;
    cofactor_h1(h1, &h1bits);
    fprintf(stderr, "h1: %d bits\n", h1bits);
    for (limb_t x = 1; x < 1000000; x++) {
        fp_t xa, rhs, y;
        fp_mont_small(xa, x);
        fp_sqr(rhs, xa);
        fp_mul(rhs, rhs, xa);        /* x^3 */
        ec1_init();
        fp_t ax; fp_mul(ax, xa, EC1_A);
        fp_add(rhs, rhs, ax);        /* x^3 + x */
        if (!fp_sqrt5(y, rhs)) continue;
        pt1_t P = { {0}, {0}, 0 };
        fp_copy(P.x, xa); fp_copy(P.y, y);
        if (!ec1_on_curve(&P)) continue;
        pt1_t G, rG;
        ec1_mul(&G, &P, h1, h1bits);
        if (G.inf) { if (x < 3000) fprintf(stderr, "x=%llu: [h1]P == O\n", (unsigned long long)x); continue; }
        ec1_mul(&rG, &G, ELIPS_ORDER, ELIPS_ORDER_BITS);
        if (!rG.inf) { if (x < 3000) fprintf(stderr, "x=%llu: [r][h1]P != O\n", (unsigned long long)x); continue; }
        /* cross-check with the library's own group law (y^2 = x^3 + x on
         * KSS16): ep_mul on P must agree with the affine ec1_mul on [h1]P. */
        ep_t Pe, rPe;
        ep_from_affine(&Pe, P.x, P.y);
        if (!ep_on_curve(&Pe)) {
            fprintf(stderr, "x=%llu: ep_on_curve says P not on y^2=x^3+x\n",
                    (unsigned long long)x);
            continue;
        }
        ep_mul(&rPe, &Pe, ELIPS_ORDER, ELIPS_ORDER_BITS);
        /* [r]P need not be O for a random P in E(Fp) = [h1] x E[r]; only
         * [r]([h1]P) = O is required, which rG above already checked.
         * Cross-check instead that ep_mul([r][h1]) agrees with affine. */
        ep_t rHPe; ep_mul(&rHPe, &Pe, h1, h1bits); ep_mul(&rHPe, &rHPe, ELIPS_ORDER, ELIPS_ORDER_BITS);
        if (!ep_is_infinity(&rHPe)) {
            fprintf(stderr, "x=%llu: ep_mul [r][h1]P != O (library curve mismatch!)\n",
                    (unsigned long long)x);
            continue;
        }
        /* and the library's [h1]P must agree with the affine [h1]P */
        ep_t hPe; ep_mul(&hPe, &Pe, h1, h1bits);
        ep_t Ge; ep_from_affine(&Ge, G.x, G.y);
        if (!ep_eq(&hPe, &Ge)) {
            fprintf(stderr, "x=%llu: ep_mul [h1]P != affine [h1]P (library curve mismatch!)\n",
                    (unsigned long long)x);
            continue;
        }
        *g = G;
        return 1;
    }
    return 0;
}

/* --- G2 by the Frobenius projector ------------------------------------------
 * G2 = ker(pi - [p]) inside E(Fp16)[r].  For a random S in E(Fp16),
 * D = pi(S) - S lies in the p-eigenspace of pi on E[r] (pi has eigenvalues
 * 1 and p there: char. poly X^2 - tX + p and p is a root mod r because
 * t - p = 1 mod r), so after clearing the cofactor, G2 = [h16] D with
 * h16 = #E(Fp16)/r, #E(Fp16) = p^16 + 1 - s16, s_n the trace recurrence
 * s_0 = 2, s_1 = t, s_n = t s_{n-1} - p s_{n-2}.  r | #E(Fp16) because k = 16
 * is the embedding degree. */

#define W16 86   /* limbs for p^16 (339*16 = 5424 bits = 85 limbs) */

/* Signed wide recurrence (sign flag per value), W16 limbs of magnitude. */
static void srec(limb_t *sout, int *signout, int *bitsout)
{
    limb_t p[WL], t[WL];
    memset(p, 0, sizeof p);  memcpy(p, FP_MODULUS, sizeof(fp_t));
    memset(t, 0, sizeof t);
    for (int i = 0; i < (ELIPS_TRACE_BITS + 63) / 64; i++) t[i] = ELIPS_TRACE[i];
    /* s_n = t*s_{n-1} - p*s_{n-2} with signs carried explicitly: each value
     * is (magnitude, sign), and c = sb*(t*b) - sa*(p*a) is combined as
     * magnitudes with the sign rules. */
    limb_t a[W16], b[W16]; int sa = 1, sb = 1;   /* s0 = 2 (+), s1 = t (+) */
    memset(a, 0, sizeof a); a[0] = 2;
    memset(b, 0, sizeof b); memcpy(b, t, WL * sizeof(limb_t));
    for (int n = 2; n <= 16; n++) {
        limb_t tb[2 * W16], pa[2 * W16];
        memset(tb, 0, sizeof tb); w_mul_ww(tb, t, WL, b, W16);
        memset(pa, 0, sizeof pa); w_mul_ww(pa, p, WL, a, W16);
        int sc; limb_t c[W16];
        if (sa == sb) {           /* c = sb*(tb - pa) with sign flip if tb < pa */
            if (w_cmp(tb, pa, 2 * W16) >= 0) { w_sub(c, tb, pa, 2 * W16); sc = sb; }
            else { w_sub(c, pa, tb, 2 * W16); sc = -sb; }
        } else {                  /* c = sb*tb + (-sa)*pa... signs differ: magnitudes add */
            w_add(c, tb, pa, 2 * W16); sc = sb;
        }
        memcpy(a, b, W16 * sizeof(limb_t)); sa = sb;
        memcpy(b, c, W16 * sizeof(limb_t)); sb = sc;
    }
    memcpy(sout, b, W16 * sizeof(limb_t));
    *signout = sb;
    *bitsout = w_bits(sout, W16);
    if (getenv("KSS16_DEBUG")) {
        fprintf(stderr, "s16 sign %d bits %d low4:", sb, *bitsout);
        for (int i = 0; i < 4; i++) fprintf(stderr, " %016llx", (unsigned long long)sout[i]);
        fprintf(stderr, "\n");
    }
}

/* #E(Fp16) = p^16 + 1 - s16 (s16 possibly negative -> +|s16|).  Returns the
 * full group order in W16 limbs and its bit length. */
static void group_order16(limb_t *n, int *nbits)
{
    limb_t p[WL];
    memset(p, 0, sizeof p);  memcpy(p, FP_MODULUS, sizeof(fp_t));
    limb_t cur[W16];
    memset(cur, 0, sizeof cur); cur[0] = 1;      /* p^0 = 1 */
    for (int i = 0; i < 16; i++) {
        limb_t nx[2 * W16];
        memset(nx, 0, sizeof nx);
        w_mul_ww(nx, p, WL, cur, W16);             /* p * p^i */
        memcpy(cur, nx, W16 * sizeof(limb_t));
    }
    limb_t s16[W16]; int ssign, sbits;
    srec(s16, &ssign, &sbits);
    /* n = p^16 + 1 - s16 */
    memset(n, 0, W16 * sizeof(limb_t));
    memcpy(n, cur, W16 * sizeof(limb_t));
    n[0] += 1;                                     /* p^16 + 1 */
    if (ssign > 0) w_sub(n, n, s16, W16);
    else           w_add(n, n, s16, W16);
    *nbits = w_bits(n, W16);
}

/* h16 = #E(Fp16) / r^2, wide limbs (r is ELIPS_ORDER).
 * NOTE: on KSS16, r^2 | #E(Fp16) (v_r = 2), so the cofactor N16/r still
 * contains one factor of r and multiplication by it is the ZERO map on
 * E(Fp16) (E(Fp16) = Z/(r c1) x Z/(r c2) with c1 c2 = h16/r).  The correct
 * cofactor that projects a random point into E(Fp16)[r] is therefore
 * N16/r^2 (coprime to r), and [N16/r^2]S has order dividing r by Lagrange
 * since [r][N16/r^2]S = [N16/r]S = O. */
static int cofactor_h16(limb_t *h, int *hbits)
{
    limb_t n[W16]; int nbits;
    group_order16(n, &nbits);
    if (getenv("KSS16_DEBUG")) {
        fprintf(stderr, "n16 bits %d, top limbs:", nbits);
        for (int i = W16 - 1; i >= W16 - 6; i--) fprintf(stderr, " %016llx", (unsigned long long)n[i]);
        fprintf(stderr, "\nlow limbs:");
        for (int i = 0; i < 4; i++) fprintf(stderr, " %016llx", (unsigned long long)n[i]);
        fprintf(stderr, "\n");
    }
    limb_t r[WL];
    memset(r, 0, sizeof r);
    for (int i = 0; i < (ELIPS_ORDER_BITS + 63) / 64; i++) r[i] = ELIPS_ORDER[i];
    /* divide n (W16 limbs) by r twice: bit-by-bit over W16 limbs. */
    limb_t q[W16];
    memset(q, 0, sizeof q);
    limb_t r2[W16]; memset(r2, 0, sizeof r2); memcpy(r2, r, WL * sizeof(limb_t));
    limb_t cur_q[W16];
    memcpy(cur_q, n, sizeof cur_q);          /* pass 0 divides n, pass 1 divides the pass-0 quotient */
    for (int pass = 0; pass < 2; pass++) {
        limb_t rem[W16];
        memset(rem, 0, sizeof rem);
        memset(q, 0, sizeof q);
        for (int i = W16 * 64 - 1; i >= 0; i--) {
            limb_t bit = (cur_q[i >> 6] >> (i & 63)) & 1;
            limb_t c = 0;
            for (int j = 0; j < W16; j++) {
                limb_t nc = rem[j] >> 63;
                rem[j] = (rem[j] << 1) | c;
                c = nc;
            }
            rem[0] |= bit;
            if (w_cmp(rem, r2, W16) >= 0) {
                w_sub(rem, rem, r2, W16);
                q[i >> 6] |= (limb_t)1 << (i & 63);
            }
        }
        if (!w_is_zero(rem, W16)) {
            fprintf(stderr, "r^%d does not divide #E(Fp16)\n", pass + 1);
            return 0;
        }
        memcpy(cur_q, q, sizeof cur_q);
    }
    memset(h, 0, W16 * sizeof(limb_t));
    memcpy(h, q, W16 * sizeof(limb_t));
    *hbits = w_bits(h, W16);
    return 1;
}

/* Fp16 square test and Tonelli-Shanks sqrt live in the library now
 * (src/arith/fp16_sqrt.c, declared in elips/kss16_pairing.h); this tool just
 * calls fp16_is_square / fp16_sqrt.  #Fp16* = p^16 - 1 with v2 = 17, since
 * p = 5 mod 8: v2(p-1) = 2 and each p^(2^j)+1 for j >= 1 is 2 mod 4. */

/* Find G2 = (pi - 1)([h16] S) for random S in E(Fp16), where now
 * h16 = #E(Fp16)/r^2 (r^2 | #E(Fp16) on KSS16, so N16/r would be divisible
 * by r and act as the zero map; N16/r^2 is coprime to r and projects into
 * E(Fp16)[r] by Lagrange: [r][N16/r^2]S = [N16/r]S = O).
 * On E[r] the Frobenius satisfies pi^2 - t pi + [p] = 0 and t - p = 1
 * (mod r), hence (pi - [p])(pi - 1) = (t-p-1) pi = [0] on E[r], so
 * D = (pi-1)Sr already lies in ker(pi - [p]) <= E[r] = G2. */
static int find_g2(ep16_t *g)
{
    limb_t h16[W16]; int h16bits;
    if (!cofactor_h16(h16, &h16bits)) return 0;
    fprintf(stderr, "h16 = #E(Fp16)/r^2: %d bits\n", h16bits);
    limb_t n16[W16]; int n16bits;
    group_order16(n16, &n16bits);
    fprintf(stderr, "N16 = #E(Fp16): %d bits\n", n16bits);

    int sqrt_fail = 0;
    for (int trial = 0; trial < 64; trial++) {
        if (trial % 4 == 0) fprintf(stderr, "g2 trial %d\n", trial);
        /* random x in Fp16, rhs = x^3 + x, sqrt */
        fp16_t x, rhs, y;
        for (int i = 0; i < 16; i++) if (fp_rand(x[i])) return 0;
        fp16_sqr(rhs, x);
        fp16_mul(rhs, rhs, x);
        { fp16_t ax, a4; fp16_set_zero(a4); a4[0][0] = 1; fp_mul(a4[0], a4[0], FP_R2);
          fp16_mul(ax, x, a4); fp16_add(rhs, rhs, ax); }   /* x^3 + x */
        if (!fp16_sqrt(y, rhs)) { sqrt_fail++; continue; }
        ep16_t S;
        ep16_from_affine(&S, x, y);
        if (!ep16_on_curve(&S)) {
            fprintf(stderr, "trial %d: S not on curve (fp16_sqrt bug!)\n", trial);
            continue;
        }
        if (trial == 0) {
            /* one-time validation: group law + Frobenius + group order */
            ep16_t nS; ep16_mul(&nS, &S, n16, n16bits);
            ep16_t hS; ep16_mul(&hS, &S, h16, h16bits);
            ep16_t rH; ep16_mul(&rH, &hS, ELIPS_ORDER, ELIPS_ORDER_BITS);
            fprintf(stderr, "validation [N16]S==O: %d (want 1), [h16]S==O: %d (want 0), [r][h16]S==O: %d (want 1)\n",
                    ep16_is_infinity(&nS), ep16_is_infinity(&hS), ep16_is_infinity(&rH));
            (void)0;
        }
        ep16_t Sr;
        ep16_mul(&Sr, &S, h16, h16bits);   /* Sr in E(Fp16)[r] */
        if (ep16_is_infinity(&Sr)) continue;
        ep16_t piSr, D;
        ep16_frobenius(&piSr, &Sr);
        ep16_neg(&D, &Sr);
        ep16_add(&D, &piSr, &D);           /* D = pi(Sr) - Sr, in G2 */
        if (ep16_is_infinity(&D)) continue;
        if (!ep16_on_curve(&D)) { fprintf(stderr, "trial %d: D not on curve!\n", trial); continue; }
        ep16_t Q = D;
        ep16_t rQ;
        ep16_mul(&rQ, &Q, ELIPS_ORDER, ELIPS_ORDER_BITS);
        if (!ep16_is_infinity(&rQ)) { fprintf(stderr, "trial %d: [r]Q != O\n", trial); continue; }
        if (!kss16_g2_in_subgroup(&Q)) { fprintf(stderr, "trial %d: subgroup check failed\n", trial); continue; }
        ep16_copy(g, &Q);
        fprintf(stderr, "g2 found at trial %d (sqrt failures so far: %d)\n", trial, sqrt_fail);
        return 1;
    }
    return 0;
}

/* --- output helpers --------------------------------------------------------- */

static void print_hex_fp(FILE *f, const fp_t a)
{
    limb_t l[FP_LIMBS];
    fp_to_limbs(l, a);
    for (int i = FP_LIMBS - 1; i >= 0; i--) fprintf(f, "%016llx", (unsigned long long)l[i]);
}

int main(void)
{
    if (getenv("KSS16_PROBE")) {
        /* fp16 arithmetic self-test before the slow generator search */
        fp16_t a, b, s, r, r2, f, f2, ab;
        int ok = 0, fail = 0;
        for (int t = 0; t < 20; t++) {
            for (int i = 0; i < 16; i++) if (fp_rand(a[i])) return 2;
            fp16_sqr(s, a);
            if (!fp16_sqrt(r, s)) { fail++; continue; }
            fp16_sqr(r2, r);
            if (fp16_eq(r2, s)) ok++; else fail++;
        }
        printf("fp16_sqrt round-trip: ok=%d fail=%d\n", ok, fail);
        for (int i = 0; i < 16; i++) { if (fp_rand(a[i])) return 2; if (fp_rand(b[i])) return 2; }
        limb_t e3[1] = { 3 };
        fp16_exp(r, a, e3, 64);
        fp16_mul(f, a, a); fp16_mul(f, f, a);
        printf("fp16_exp(a,3)==a^3: %d\n", fp16_eq(r, f));
        fp16_frobenius(f, a);
        for (int i = 1; i < 16; i++) fp16_frobenius(f, f);
        printf("fro^16==id: %d\n", fp16_eq(f, a));
        fp16_mul(ab, a, b);
        fp16_frobenius(f, ab);
        fp16_frobenius(f2, a); fp16_t f3; fp16_frobenius(f3, b); fp16_mul(f2, f2, f3);
        printf("fro multiplicative: %d\n", fp16_eq(f, f2));
        fp16_add(ab, a, b);
        fp16_frobenius(f, ab);
        fp16_frobenius(f2, a); fp16_t f4; fp16_frobenius(f4, b); fp16_add(f2, f2, f4);
        printf("fro additive: %d\n", fp16_eq(f, f2));
        /* fp16_inv round-trip */
        fp16_inv(r, a); fp16_mul(r2, r, a);
        printf("fp16_inv: a*a^-1==1: %d\n", fp16_is_one(r2));
        /* Fermat: a^(p^16-1) == 1 for a != 0 (exercises big-exponent fp16_exp) */
        {
            limb_t p[WL]; memset(p, 0, sizeof p); memcpy(p, FP_MODULUS, sizeof(fp_t));
            limb_t qm1[W16]; memset(qm1, 0, sizeof qm1); qm1[0] = 1;
            for (int i = 0; i < 16; i++) {
                limb_t nx[2 * W16]; memset(nx, 0, sizeof nx);
                w_mul_ww(nx, p, WL, qm1, W16); memcpy(qm1, nx, W16 * sizeof(limb_t));
            }
            qm1[0] -= 1;
            int qb = w_bits(qm1, W16);
            fp16_exp(r, a, qm1, qb);
            printf("Fermat a^(p^16-1)==1: %d (qbits=%d)\n", fp16_is_one(r), qb);
            /* Euler: s^((q-1)/2) for square s must be 1 */
            fp16_t sq; fp16_sqr(sq, a);
            limb_t half[W16];
            for (int i = 0; i < W16; i++) {
                limb_t lo = (i + 1 < W16) ? qm1[i + 1] : 0;
                half[i] = (qm1[i] >> 1) | (lo << 63);
            }
            fp16_exp(r, sq, half, qb - 1);
            printf("Euler on square == 1: %d ; is_square(sq)=%d\n", fp16_is_one(r), fp16_is_square(sq));
            fp16_exp(r, a, half, qb - 1);
            printf("Euler on random a (should be +-1, i.e. not 0): zero=%d\n", fp16_is_zero(r));
        }
        /* ep16 group law: [2]P via dbl vs add */
        fp16_t x, rhs, y;
        int got_sqrt = 0;
        for (int tries = 0; tries < 200 && !got_sqrt; tries++) {
            for (int i = 0; i < 16; i++) if (fp_rand(x[i])) return 2;
            fp16_sqr(rhs, x); fp16_mul(rhs, rhs, x);
            { fp16_t ax, a4; fp16_set_zero(a4); a4[0][0] = 1; fp_mul(a4[0], a4[0], FP_R2);
              fp16_mul(ax, x, a4); fp16_add(rhs, rhs, ax); }   /* x^3 + x */
            got_sqrt = fp16_sqrt(y, rhs);
        }
        if (!got_sqrt) { printf("sqrt of x^3+x failed 200 times\n"); return 2; }
        ep16_t P, d, s2p;
        ep16_from_affine(&P, x, y);
        {
            fp16_t l, rr2, a4, ax; fp16_sqr(l, y); fp16_sqr(rr2, x); fp16_mul(rr2, rr2, x);
            fp16_set_zero(a4); a4[0][0] = 1; fp_mul(a4[0], a4[0], FP_R2);
            fp16_mul(ax, x, a4); fp16_add(rr2, rr2, ax);
            printf("affine on-curve y^2==x^3+x: %d\n", fp16_eq(l, rr2));
            /* projective curve equation for P itself (z=1): Y^2 Z == X^3 + 4 X Z^2 */
            fp16_t lhs, rhs, t, axz;
            fp16_mul(lhs, P.y, P.y); fp16_mul(lhs, lhs, P.z);
            fp16_mul(t, P.x, P.x); fp16_mul(t, t, P.x);
            fp16_mul(axz, P.x, P.z); fp16_mul(axz, axz, P.z);
            fp16_mul(axz, axz, a4);
            fp16_add(rhs, t, axz);
            printf("P projective eq: %d\n", fp16_eq(lhs, rhs));
        }
        ep16_dbl(&d, &P);
        ep16_add(&s2p, &P, &P);
        printf("ep16 dbl==add(P,P): %d, d on curve: %d\n", ep16_eq(&d, &s2p), ep16_on_curve(&d));
        /* brute-force reference doubling in affine, then embed */
        {
            fp16_t lam, xr, yr, num, den, din, x2, l2, a4, two16;
            fp16_set_zero(a4); a4[0][0] = 1; fp_mul(a4[0], a4[0], FP_R2);
            fp16_sqr(x2, x);
            fp16_add(num, x2, x2); fp16_add(num, num, x2); fp16_add(num, num, a4);
            fp16_set_one(two16); fp16_add(two16, two16, two16);   /* 2 */
            fp16_mul(den, y, two16);
            fp16_inv(din, den);
            fp16_mul(lam, num, din);
            fp16_sqr(l2, lam);
            fp16_add(xr, x, x); fp16_sub(xr, l2, xr);
            fp16_sub(yr, x, xr); fp16_mul(yr, lam, yr); fp16_sub(yr, yr, y);
            ep16_t ref; ep16_from_affine(&ref, xr, yr);
            printf("dbl == affine-embedded ref: %d (ref on curve %d)\n", ep16_eq(&d, &ref), ep16_on_curve(&ref));
            fp16_t cx, cy;
            fp16_mul(cx, xr, d.z);
            fp16_mul(cy, yr, d.z);
            printf("dbl cross-mult: x %d y %d ; d.z==2y? ", fp16_eq(d.x, cx), fp16_eq(d.y, cy));
            fp16_t twoyz; fp16_mul(twoyz, y, two16);
            fp16_mul(twoyz, twoyz, P.z);
            printf("%d\n", fp16_eq(d.z, twoyz));
            /* compare x only: d.x should be X3 * (2y)^2 with X3 = C^2-2B in z=1 units.
             * Instead directly recompute the projective formula by hand here: */
            {
                fp16_t A, B, C, X3, Y3, Z3, t;
                fp16_mul(A, y, y);
                fp16_mul(B, x, A); fp16_add(B, B, B); fp16_add(B, B, B);      /* 4 x y^2 */
                fp16_sqr(C, x); fp16_add(C, C, C); fp16_add(C, C, x);          /* 3 x^2 */
                fp16_add(C, C, a4);                                            /* + a = +4 */
                fp16_sqr(X3, C); fp16_sub(X3, X3, B); fp16_sub(X3, X3, B);     /* C^2 - 2B */
                fp16_sub(Y3, B, X3); fp16_mul(Y3, C, Y3);
                fp16_sqr(t, A); fp16_add(t, t, t); fp16_add(t, t, t); fp16_add(t, t, t); /* 8 y^4 */
                fp16_sub(Y3, Y3, t);
                fp16_add(Z3, y, y);                                            /* 2y */
                /* d should equal (X3*Z3^2, Y3*Z3^3, Z3) */
                fp16_t z2, z3, ex, ey;
                fp16_sqr(z2, Z3); fp16_mul(z3, z2, Z3);
                fp16_mul(ex, X3, z2); fp16_mul(ey, Y3, z3);
                printf("hand dbl: d.x==X3*Z3^2: %d  d.y==Y3*Z3^3: %d\n", fp16_eq(d.x, ex), fp16_eq(d.y, ey));
                /* maybe the library's Z3 = 2YZ but the x/y use a different scale.
                 * Check ratio d.x / ex and d.y / ey are equal (same scale factor): */
                fp16_t rx, ry, rinv;
                fp16_inv(rinv, ex); fp16_mul(rx, d.x, rinv);
                fp16_inv(rinv, ey); fp16_mul(ry, d.y, rinv);
                printf("scale d.x/ex == d.y/ey: %d\n", fp16_eq(rx, ry));
                /* and is the point (d.x, d.y, d.z) on the curve in projective form? */
                {
                    fp16_t lhs, rhs, t, axz;
                    fp16_mul(lhs, d.y, d.y); fp16_mul(lhs, lhs, d.z);
                    fp16_mul(t, d.x, d.x); fp16_mul(t, t, d.x);
                    fp16_mul(axz, d.x, d.z); fp16_mul(axz, axz, d.z);
                    fp16_mul(axz, axz, a4);
                    fp16_add(rhs, t, axz);
                    printf("d projective curve eq: %d\n", fp16_eq(lhs, rhs));
                }
            }
        }
        ep16_t m5, sum;
        limb_t five[1] = { 5 };
        ep16_mul(&m5, &P, five, 64);
        ep16_add(&sum, &P, &P); ep16_add(&sum, &sum, &P); ep16_add(&sum, &sum, &P); ep16_add(&sum, &sum, &P);
        printf("ep16_mul 5 == 5 adds: %d\n", ep16_eq(&m5, &sum));
        return fail ? 1 : 0;
    }
    pt1_t G1;
    if (!find_g1(&G1)) { fprintf(stderr, "G1 search failed\n"); return 1; }
    printf("G1 found, on curve: %d\n", ec1_on_curve(&G1));

    /* convert G1 to ep_t (library type) for the pairing: ep_t is homogeneous
     * projective with z=1; but ep group law is for a=0 curves.  The pairing
     * code takes affine x,y via kss16_pairing's P as ep_t with z=FP_ONE --
     * check the pairing API: it uses ep_t but only reads x,y after making
     * them affine.  We pass affine coords with z = one. */
    ep_t P1;
    fp_copy(P1.x, G1.x);
    fp_copy(P1.y, G1.y);
    fp_set_one(P1.z);

    ep16_t G2;
    if (!find_g2(&G2)) { fprintf(stderr, "G2 search failed\n"); return 1; }
    printf("G2 found, on curve: %d, in subgroup: %d\n",
           ep16_on_curve(&G2), kss16_g2_in_subgroup(&G2));

    fp16_t e;
    if (!kss16_pairing(e, &P1, &G2)) { fprintf(stderr, "pairing failed\n"); return 1; }
    printf("e(G1,G2) != 1: %d\n", !fp16_is_one(e));

    fp16_t er;
    fp16_exp(er, e, ELIPS_ORDER, ELIPS_ORDER_BITS);
    printf("e^r == 1: %d\n", fp16_is_one(er));

    /* bilinearity checks */
    limb_t a[1] = {31}, b[1] = {11};
    pt1_t aP; ec1_mul(&aP, &G1, a, 64);
    ep_t aPe; fp_copy(aPe.x, aP.x); fp_copy(aPe.y, aP.y); fp_set_one(aPe.z);
    fp16_t ea;
    kss16_pairing(ea, &aPe, &G2);
    fp16_t ea_exp; fp16_exp(ea_exp, e, a, 64);
    printf("e([31]P,Q) == e^31: %d\n", fp16_eq(ea, ea_exp));

    /* e(P, [11]Q) == e^11 */
    ep16_t bQ; ep16_mul(&bQ, &G2, b, 64);
    fp16_t eb;
    kss16_pairing(eb, &P1, &bQ);
    fp16_t eb_exp; fp16_exp(eb_exp, e, b, 64);
    printf("e(P,[11]Q) == e^11: %d\n", fp16_eq(eb, eb_exp));

    /* e([31]P,[11]Q) == e^(31*11) */
    fp16_t eab;
    kss16_pairing(eab, &aPe, &bQ);
    limb_t ab[1] = {31 * 11};
    fp16_t eab_exp; fp16_exp(eab_exp, e, ab, 64);
    printf("e([31]P,[11]Q) == e^341: %d\n", fp16_eq(eab, eab_exp));

    /* e(P1+P2, Q) == e(P1,Q) e(P2,Q) */
    pt1_t G1b; ec1_mul(&G1b, &G1, (limb_t[1]){7}, 64);
    pt1_t sum; ec1_add(&sum, &G1, &G1b);
    ep_t sumE; fp_copy(sumE.x, sum.x); fp_copy(sumE.y, sum.y); fp_set_one(sumE.z);
    fp16_t es, e1, e2, prod;
    kss16_pairing(es, &sumE, &G2);
    kss16_pairing(e1, &P1, &G2);
    ep_t G1bE; fp_copy(G1bE.x, G1b.x); fp_copy(G1bE.y, G1b.y); fp_set_one(G1bE.z);
    kss16_pairing(e2, &G1bE, &G2);
    fp16_mul(prod, e1, e2);
    printf("e(P+[7]P,Q) == e(P,Q)e([7]P,Q): %d\n", fp16_eq(es, prod));

    /* Tate cross-check */
    fp16_t et;
    if (kss16_tate_pairing(et, &P1, &G2)) {
        printf("tate e^r == 1: ");
        fp16_t etr; fp16_exp(etr, et, ELIPS_ORDER, ELIPS_ORDER_BITS);
        printf("%d\n", fp16_is_one(etr));
        /* ate and tate may differ by exponent; check both are r-th roots of unity
         * and nonzero: bilinearity of ate already shown; tate is the reference */
    } else {
        printf("tate pairing failed\n");
    }

    /* write KAT vector: plain hex of e(G1,G2) 16 coeffs, plus generators */
    FILE *vf = fopen("test/kat/pairing_kss16.vec", "w");
    if (vf) {
        fprintf(vf, "# KSS16 pairing KAT (generated by tools/kss16_gen)\n");
        fprintf(vf, "G1x = "); print_hex_fp(vf, G1.x); fprintf(vf, "\n");
        fprintf(vf, "G1y = "); print_hex_fp(vf, G1.y); fprintf(vf, "\n");
        for (int i = 0; i < 16; i++) {
            fprintf(vf, "e[%d] = ", i); print_hex_fp(vf, e[i]); fprintf(vf, "\n");
        }
        fclose(vf);
        printf("wrote test/kat/pairing_kss16.vec\n");
    }
    /* write C constants (Montgomery form) for the params header */
    FILE *gf = fopen("/tmp/kss16_gens.txt", "w");
    if (gf) {
        fprintf(gf, "/* EP_GEN_X (Montgomery) */\n");
        fprintf(gf, "static const limb_t EP_GEN_X[FP_LIMBS] = {\n");
        for (int i = 0; i < FP_LIMBS; i++) fprintf(gf, "    UINT64_C(0x%016llx)%s\n", (unsigned long long)G1.x[i], i + 1 < FP_LIMBS ? "," : "");
        fprintf(gf, "};\n");
        fprintf(gf, "static const limb_t EP_GEN_Y[FP_LIMBS] = {\n");
        for (int i = 0; i < FP_LIMBS; i++) fprintf(gf, "    UINT64_C(0x%016llx)%s\n", (unsigned long long)G1.y[i], i + 1 < FP_LIMBS ? "," : "");
        fprintf(gf, "};\n");
        /* G2 affine */
        fp16_t G2aff_x, G2aff_y; ep16_to_affine(G2aff_x, G2aff_y, &G2);
        fprintf(gf, "static const limb_t EP2_GEN_X[16][FP_LIMBS] = {\n");
        for (int j = 0; j < 16; j++) {
            fprintf(gf, "    {");
            for (int i = 0; i < FP_LIMBS; i++) fprintf(gf, "UINT64_C(0x%016llx)%s", (unsigned long long)G2aff_x[j][i], i + 1 < FP_LIMBS ? ", " : "");
            fprintf(gf, "}%s\n", j + 1 < 16 ? "," : "");
        }
        fprintf(gf, "};\n");
        fprintf(gf, "static const limb_t EP2_GEN_Y[16][FP_LIMBS] = {\n");
        for (int j = 0; j < 16; j++) {
            fprintf(gf, "    {");
            for (int i = 0; i < FP_LIMBS; i++) fprintf(gf, "UINT64_C(0x%016llx)%s", (unsigned long long)G2aff_y[j][i], i + 1 < FP_LIMBS ? ", " : "");
            fprintf(gf, "}%s\n", j + 1 < 16 ? "," : "");
        }
        fprintf(gf, "};\n");
        fclose(gf);
        printf("wrote /tmp/kss16_gens.txt\n");
    }
    return 0;
}
