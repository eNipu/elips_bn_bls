/*
 * Fp16 = Fp[w]/(w^16 - 2) arithmetic for the KSS16 curve.
 * See include/elips/fp16.h, MATHEMATICS.md Section 3.4, and the flat-basis
 * Python textbook oracle in tools/reference/kss16_ref.py.
 *
 * Tower structure
 * ---------------
 * Elements remain stored in the flat monomial basis 1, w, w^2, ..., w^15, so
 * every caller and KAT vector sees the defining polynomial Fp[w]/(w^16 - 2)
 * directly.  Internally, multiplication, squaring, norm and inversion evaluate
 * Fp16 as the 4-level quadratic tower
 *
 *     Fp -> Fp2  = Fp[u]/(u^2 - 2)     (u = w^8)
 *        -> Fp4  = Fp2[v]/(v^2 - u)    (v = w^4)
 *        -> Fp8  = Fp4[z]/(z^2 - v)    (z = w^2)
 *        -> Fp16 = Fp8[w]/(w^2 - z)
 *
 * Writing an exponent k in binary as b0 + 2*b1 + 4*b2 + 8*b3 gives
 * w^k = w^b0 * z^b1 * v^b2 * u^b3, so moving between the flat basis and the
 * contiguous tower layout is purely the 4-bit bit-reversal permutation
 * TOWER_IDX -- zero field multiplications, zero additions.
 *
 * Operation counts (Fp multiplications):
 *   - fp16_mul      : 3^4 = 81   (was 271 in flat schoolbook: 3.35x fewer)
 *   - fp16_sqr      : 3^3 * 2 = 54 (2-mul Chung-Hasan at Fp2, 3-sqr Karatsuba
 *                                  above: 5.02x fewer than schoolbook)
 *   - fp16_norm_fp2 : 36 + 12 + 4 = 52
 *   - fp16_inv      : 134 + 1 fp_inv (tower conjugate-norm descent: >20x fewer)
 *
 * Frobenius: p = 16q + 13, so w^p = 2^q w^13 and w^(ip) = G[i] w^((13i) mod 16)
 * with G[i] = 2^(iq + (13i)//16) mod p, precomputed in Montgomery form in
 * kss16_params.h (ELIPS_FRO_G).
 */
#include "elips/fp16.h"
#include "arith/ct.h"
#include <string.h>

/* Branchless division by 2 mod p in Montgomery form: (a + (a odd ? p : 0)) >> 1.
 * KSS16 has FP_BITS = 339 < 64*6 - 1, so a + p never overflows limb 5. */
static inline void fp_hlv_local(fp_t r, const fp_t a)
{
    limb_t mask = ct_mask((limb_t)0 - (a[0] & (limb_t)1));
    limb_t tmp[FP_LIMBS];
    limb_t carry = 0;
    for (int i = 0; i < FP_LIMBS; i++) {
        limb_t m = FP_MODULUS[i] & mask;
        limb_t s1 = a[i] + m;
        limb_t c1 = (s1 < a[i]);
        limb_t s2 = s1 + carry;
        limb_t c2 = (s2 < s1);
        tmp[i] = s2;
        carry = c1 | c2;
    }
    for (int i = 0; i < FP_LIMBS - 1; i++)
        r[i] = (tmp[i] >> 1) | (tmp[i + 1] << 63);
    r[FP_LIMBS - 1] = (tmp[FP_LIMBS - 1] >> 1) | (carry << 63);
}

/* 4-bit bit-reversal mapping tower leaves to flat w^k exponents. */
static const unsigned char TOWER_IDX[16] = {
    0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15
};

static inline void to_tower(fp_t dst[16], const fp16_t src)
{
    for (int i = 0; i < 16; i++) fp_copy(dst[i], src[TOWER_IDX[i]]);
}

static inline void from_tower(fp16_t dst, const fp_t src[16])
{
    for (int i = 0; i < 16; i++) fp_copy(dst[TOWER_IDX[i]], src[i]);
}

/* --- Level 1: Fp2 = Fp[u]/(u^2 - 2) -------------------------------------- */

static inline void t2_add(fp_t *r, const fp_t *a, const fp_t *b)
{
    fp_add(r[0], a[0], b[0]);
    fp_add(r[1], a[1], b[1]);
}

static inline void t2_sub(fp_t *r, const fp_t *a, const fp_t *b)
{
    fp_sub(r[0], a[0], b[0]);
    fp_sub(r[1], a[1], b[1]);
}

static inline void t2_neg(fp_t *r, const fp_t *a)
{
    fp_neg(r[0], a[0]);
    fp_neg(r[1], a[1]);
}

/* (a0 + a1 u) * u = 2 a1 + a0 u. */
static inline void t2_mul_xi(fp_t *r, const fp_t *a)
{
    fp_t a0, two_a1;
    fp_copy(a0, a[0]);
    fp_add(two_a1, a[1], a[1]);
    fp_copy(r[0], two_a1);
    fp_copy(r[1], a0);
}

/* Karatsuba: 3 fp_mul. */
static inline void t2_mul(fp_t *r, const fp_t *a, const fp_t *b)
{
    fp_t m0, m1, s0, s1, m2, two_m1;
    fp_mul(m0, a[0], b[0]);
    fp_mul(m1, a[1], b[1]);
    fp_add(s0, a[0], a[1]);
    fp_add(s1, b[0], b[1]);
    fp_mul(m2, s0, s1);
    fp_add(two_m1, m1, m1);
    fp_add(r[0], m0, two_m1);
    fp_sub(m2, m2, m0);
    fp_sub(r[1], m2, m1);
}

/* Chung-Hasan squaring for u^2 = 2:
 *   m0 = a0 * a1
 *   m1 = (a0 + a1)(a0 + 2 a1) = a0^2 + 3 a0 a1 + 2 a1^2
 *   c0 = m1 - 3 m0 = a0^2 + 2 a1^2,  c1 = 2 m0.  2 fp_mul. */
static inline void t2_sqr(fp_t *r, const fp_t *a)
{
    fp_t m0, s0, s1, m1, two_m0, three_m0;
    fp_mul(m0, a[0], a[1]);
    fp_add(s0, a[0], a[1]);
    fp_add(s1, s0, a[1]);
    fp_mul(m1, s0, s1);
    fp_add(two_m0, m0, m0);
    fp_add(three_m0, two_m0, m0);
    fp_sub(r[0], m1, three_m0);
    fp_copy(r[1], two_m0);
}

/* (a0 + a1 u)^-1 = (a0 - a1 u) / (a0^2 - 2 a1^2).  4 fp_mul + 1 fp_inv. */
static inline void t2_inv(fp_t *r, const fp_t *a)
{
    fp_t s0, s1, two_s1, den, di, c0, c1;
    fp_sqr(s0, a[0]);
    fp_sqr(s1, a[1]);
    fp_add(two_s1, s1, s1);
    fp_sub(den, s0, two_s1);
    fp_inv(di, den);
    fp_mul(c0, a[0], di);
    fp_mul(c1, a[1], di);
    fp_copy(r[0], c0);
    fp_neg(r[1], c1);
}

/* --- Levels 2..4: K[X]/(X^2 - xi) over Fp2 (4), Fp4 (8), Fp8 (16) -------- */

#define DEFINE_QUAD_SUB(PFX, SUB, H)                                          \
static inline void PFX##_add(fp_t *r, const fp_t *a, const fp_t *b)           \
{                                                                             \
    SUB##_add(r, a, b);                                                       \
    SUB##_add(r + (H), a + (H), b + (H));                                     \
}                                                                             \
static inline void PFX##_sub(fp_t *r, const fp_t *a, const fp_t *b)           \
{                                                                             \
    SUB##_sub(r, a, b);                                                       \
    SUB##_sub(r + (H), a + (H), b + (H));                                     \
}                                                                             \
static inline void PFX##_neg(fp_t *r, const fp_t *a)                          \
{                                                                             \
    SUB##_neg(r, a);                                                          \
    SUB##_neg(r + (H), a + (H));                                              \
}                                                                             \
static inline void PFX##_mul_xi(fp_t *r, const fp_t *a)                       \
{                                                                             \
    fp_t lo[H], hi[H];                                                        \
    SUB##_mul_xi(lo, a + (H));                                                \
    for (int i = 0; i < (H); i++) fp_copy(hi[i], a[i]);                       \
    for (int i = 0; i < (H); i++) fp_copy(r[i], lo[i]);                       \
    for (int i = 0; i < (H); i++) fp_copy(r[(H) + i], hi[i]);                 \
}

#define DEFINE_QUAD_CORE(PFX, SUB, H)                                         \
static inline void PFX##_mul(fp_t *r, const fp_t *a, const fp_t *b)           \
{                                                                             \
    fp_t m0[H], m1[H], s0[H], s1[H], m2[H], t[H];                             \
    SUB##_mul(m0, a, b);                                                      \
    SUB##_mul(m1, a + (H), b + (H));                                          \
    SUB##_add(s0, a, a + (H));                                                \
    SUB##_add(s1, b, b + (H));                                                \
    SUB##_mul(m2, s0, s1);                                                    \
    SUB##_mul_xi(t, m1);                                                      \
    SUB##_add(r, m0, t);                                                      \
    SUB##_sub(m2, m2, m0);                                                    \
    SUB##_sub(r + (H), m2, m1);                                               \
}                                                                             \
static inline void PFX##_sqr(fp_t *r, const fp_t *a)                          \
{                                                                             \
    fp_t s0[H], s1[H], sum[H], s2[H], t[H];                                   \
    SUB##_sqr(s0, a);                                                         \
    SUB##_sqr(s1, a + (H));                                                   \
    SUB##_add(sum, a, a + (H));                                               \
    SUB##_sqr(s2, sum);                                                       \
    SUB##_mul_xi(t, s1);                                                      \
    SUB##_add(r, s0, t);                                                      \
    SUB##_sub(s2, s2, s0);                                                    \
    SUB##_sub(r + (H), s2, s1);                                               \
}                                                                             \
static inline void PFX##_norm(fp_t *r, const fp_t *a)                         \
{                                                                             \
    fp_t s0[H], s1[H], t[H];                                                  \
    SUB##_sqr(s0, a);                                                         \
    SUB##_sqr(s1, a + (H));                                                   \
    SUB##_mul_xi(t, s1);                                                      \
    SUB##_sub(r, s0, t);                                                      \
}                                                                             \
static inline void PFX##_inv(fp_t *r, const fp_t *a)                          \
{                                                                             \
    fp_t den[H], di[H], c0[H], c1[H];                                         \
    PFX##_norm(den, a);                                                       \
    SUB##_inv(di, den);                                                       \
    SUB##_mul(c0, a, di);                                                     \
    SUB##_mul(c1, a + (H), di);                                               \
    for (int i = 0; i < (H); i++) fp_copy(r[i], c0[i]);                       \
    SUB##_neg(r + (H), c1);                                                   \
}

DEFINE_QUAD_SUB(t4,  t2, 2)
DEFINE_QUAD_CORE(t4, t2, 2)
DEFINE_QUAD_SUB(t8,  t4, 4)
DEFINE_QUAD_CORE(t8, t4, 4)
DEFINE_QUAD_CORE(t16, t8, 8)

/* --- public Fp16 API ------------------------------------------------------ */

void fp16_set_zero(fp16_t r)
{
    for (int i = 0; i < 16; i++) fp_set_zero(r[i]);
}

void fp16_set_one(fp16_t r)
{
    fp16_set_zero(r);
    fp_set_one(r[0]);
}

void fp16_copy(fp16_t r, const fp16_t a)
{
    for (int i = 0; i < 16; i++) fp_copy(r[i], a[i]);
}

void fp16_add(fp16_t r, const fp16_t a, const fp16_t b)
{
    for (int i = 0; i < 16; i++) fp_add(r[i], a[i], b[i]);
}

void fp16_sub(fp16_t r, const fp16_t a, const fp16_t b)
{
    for (int i = 0; i < 16; i++) fp_sub(r[i], a[i], b[i]);
}

void fp16_neg(fp16_t r, const fp16_t a)
{
    for (int i = 0; i < 16; i++) fp_neg(r[i], a[i]);
}

void fp16_mul(fp16_t r, const fp16_t a, const fp16_t b)
{
    fp_t ta[16], tb[16], tr[16];
    to_tower(ta, a);
    to_tower(tb, b);
    t16_mul(tr, ta, tb);
    from_tower(r, tr);
}

void fp16_sqr(fp16_t r, const fp16_t a)
{
    fp_t ta[16], tr[16];
    to_tower(ta, a);
    t16_sqr(tr, ta);
    from_tower(r, tr);
}

void fp16_mul_fp(fp16_t r, const fp16_t a, const fp_t s)
{
    for (int i = 0; i < 16; i++) fp_mul(r[i], a[i], s);
}

int fp16_is_zero(const fp16_t a)
{
    int z = 1;
    for (int i = 0; i < 16; i++) z &= fp_is_zero(a[i]);
    return z;
}

int fp16_is_one(const fp16_t a)
{
    fp16_t one;
    fp16_set_one(one);
    return fp16_eq(a, one);
}

int fp16_eq(const fp16_t a, const fp16_t b)
{
    int e = 1;
    for (int i = 0; i < 16; i++) e &= fp_eq(a[i], b[i]);
    return e;
}

/* r[i'] = a[i] * G[i], i' = (13i) mod 16 -- the p Frobenius. */
void fp16_frobenius(fp16_t r, const fp16_t a)
{
    fp16_t t;
    for (int i = 0; i < 16; i++) {
        int ip = (i * ELIPS_FRO_PMOD) % 16;
        fp_mul(t[ip], a[i], ELIPS_FRO_G[i]);
    }
    fp16_copy(r, t);
}

/* r[i'] = a[i] * G2[i], i' = (9i) mod 16 -- the p^2 Frobenius. */
void fp16_frobenius2(fp16_t r, const fp16_t a)
{
    fp16_t t;
    for (int i = 0; i < 16; i++) {
        int ip = (i * ELIPS_FRO_PMOD * ELIPS_FRO_PMOD) % 16;
        fp_mul(t[ip], a[i], ELIPS_FRO2_G[i]);
    }
    fp16_copy(r, t);
}

/* p^8 Frobenius on Fp[w]/(w^16 - 2): w^(2k) is fixed and w^(2k+1) -> -w^(2k+1)
 * since 2^((p^8 - 1)/16) = -1 (mod p).  Zero multiplications. */
void fp16_frobenius8(fp16_t r, const fp16_t a)
{
    for (int i = 0; i < 16; i += 2) {
        fp_t odd;
        fp_copy(r[i], a[i]);
        fp_neg(odd, a[i + 1]);
        fp_copy(r[i + 1], odd);
    }
}

/* N_{Fp16/Fp2}(a) = prod_{j=0..7} a^(p^(2j)) in Fp2 = Fp[w^8], evaluated by
 * transitive tower norm Fp16 -> Fp8 -> Fp4 -> Fp2 (52 fp_mul). */
void fp16_norm_fp2(fp16_f2_t r, const fp16_t a)
{
    fp_t ta[16], n8[8], n4[4], n2[2];
    to_tower(ta, a);
    t16_norm(n8, ta);
    t8_norm(n4, n8);
    t4_norm(n2, n4);
    fp_copy(r[0], n2[0]);
    fp_copy(r[1], n2[1]);
}

void fp16_inv(fp16_t r, const fp16_t a)
{
    if (fp16_is_zero(a)) {
        fp16_set_zero(r);
        return;
    }
    fp_t ta[16], tr[16];
    to_tower(ta, a);
    t16_inv(tr, ta);
    from_tower(r, tr);
}

void fp16_exp(fp16_t r, const fp16_t a, const limb_t *e, int ebits)
{
    fp16_t acc, b;
    fp16_set_one(acc);
    fp16_copy(b, a);
    for (int i = 0; i < ebits; i++) {
        if ((e[i >> 6] >> (i & 63)) & 1)
            fp16_mul(acc, acc, b);
        fp16_sqr(b, b);
    }
    fp16_copy(r, acc);
}

/* Multiply in Fp[w]/(w^16 - 2) by PSI_X = w^2: w^14 -> 2, w^15 -> 2 w. */
void fp16_mul_psi_x(fp16_t r, const fp16_t a)
{
    fp16_t t;
    fp_add(t[0], a[14], a[14]);
    fp_add(t[1], a[15], a[15]);
    for (int i = 2; i < 16; i++) fp_copy(t[i], a[i - 2]);
    fp16_copy(r, t);
}

/* Multiply in Fp[w]/(w^16 - 2) by PSI_Y = w^3: w^(13+k) -> 2 w^k. */
void fp16_mul_psi_y(fp16_t r, const fp16_t a)
{
    fp16_t t;
    fp_add(t[0], a[13], a[13]);
    fp_add(t[1], a[14], a[14]);
    fp_add(t[2], a[15], a[15]);
    for (int i = 3; i < 16; i++) fp_copy(t[i], a[i - 3]);
    fp16_copy(r, t);
}

/* --- Cyclotomic squaring & sparse Miller line product --------------------- */

/* 3-bit bit-reversal mapping z^k (k = 0..7, z = w^2) to t8 tower indices. */
static const unsigned char REV3[8] = { 0, 4, 2, 6, 1, 5, 3, 7 };

/* For a = A + B w in G_{Phi_16}(p), a * fro8(a) = A^2 - z B^2 = 1, so
 * B^2 = z^-1 (A^2 - 1) with z^-1 = 1/2 z^7, and
 *   a^2 = (2 A^2 - 1) + ((A + B)^2 - A^2 - B^2) w.
 * Cost: 2 t8_sqr = 36 fp_mul (vs 54 for fp16_sqr). */
void fp16_sqr_cyc(fp16_t r, const fp16_t a)
{
    fp_t ta[16], tr[16], s0[8], sum[8], s2[8], b2[8], d0;
    to_tower(ta, a);
    t8_sqr(s0, ta);
    t8_add(sum, ta, ta + 8);
    t8_sqr(s2, sum);

    /* b2 = z^-1 * (s0 - 1): z^k gets coeff of z^(k+1) for k < 7, z^7 gets (s0[0]-1)/2. */
    fp_sub(d0, s0[0], FP_ONE);
    for (int k = 0; k < 7; k++)
        fp_copy(b2[REV3[k]], s0[REV3[k + 1]]);
    fp_hlv_local(b2[REV3[7]], d0);

    /* new_A = 2 s0 - 1; new_B = s2 - s0 - b2. */
    t8_add(tr, s0, s0);
    fp_sub(tr[0], tr[0], FP_ONE);
    t8_sub(tr + 8, s2, s0);
    t8_sub(tr + 8, tr + 8, b2);
    from_tower(r, tr);
}

/* Convert between natural Fp4 monomial order (c0 + c1 v + c2 v^2 + c3 v^3)
 * and t4 tower order (c0, c2, c1, c3). */
static inline void f4_to_t4(fp_t dst[4], const fp16_f4_t src)
{
    fp_copy(dst[0], src[0]);
    fp_copy(dst[1], src[2]);
    fp_copy(dst[2], src[1]);
    fp_copy(dst[3], src[3]);
}

static inline void t4_to_f4(fp16_f4_t dst, const fp_t src[4])
{
    fp_copy(dst[0], src[0]);
    fp_copy(dst[1], src[2]);
    fp_copy(dst[2], src[1]);
    fp_copy(dst[3], src[3]);
}

/* f * (l0 + l1*w + l3*w^3): in Fp8[w]/(w^2 - z), the line's even part is
 * l0 + 0*z in Fp4 and its odd part is l1 + l3*z in Fp8.  18 + 27 + 27 = 72 fp_mul. */
void fp16_mul_sparse_013(fp16_t r, const fp16_t f,
                         const fp16_f4_t l0, const fp16_f4_t l1,
                         const fp16_f4_t l3)
{
    fp_t tf[16], tr[16], tl0[4], tl_odd[8];
    fp_t m0[8], m1[8], s0[8], s1[8], m2[8], tz[8];
    to_tower(tf, f);
    f4_to_t4(tl0, l0);
    f4_to_t4(tl_odd, l1);
    f4_to_t4(tl_odd + 4, l3);

    t4_mul(m0,     tf,     tl0);
    t4_mul(m0 + 4, tf + 4, tl0);
    t8_mul(m1, tf + 8, tl_odd);

    t8_add(s0, tf, tf + 8);
    t4_add(s1, tl0, tl_odd);
    for (int i = 0; i < 4; i++) fp_copy(s1[4 + i], tl_odd[4 + i]);
    t8_mul(m2, s0, s1);

    t8_mul_xi(tz, m1);
    t8_add(tr, m0, tz);
    t8_sub(m2, m2, m0);
    t8_sub(tr + 8, m2, m1);
    from_tower(r, tr);
}

/* --- Fp4 = Fp[v]/(v^4 - 2) subfield operations ---------------------------- */

void fp16_f4_set_zero(fp16_f4_t r)
{
    for (int i = 0; i < 4; i++) fp_set_zero(r[i]);
}

void fp16_f4_set_one(fp16_f4_t r)
{
    fp16_f4_set_zero(r);
    fp_set_one(r[0]);
}

void fp16_f4_copy(fp16_f4_t r, const fp16_f4_t a)
{
    for (int i = 0; i < 4; i++) fp_copy(r[i], a[i]);
}

int fp16_f4_is_zero(const fp16_f4_t a)
{
    int z = 1;
    for (int i = 0; i < 4; i++) z &= fp_is_zero(a[i]);
    return z;
}

int fp16_f4_eq(const fp16_f4_t a, const fp16_f4_t b)
{
    int e = 1;
    for (int i = 0; i < 4; i++) e &= fp_eq(a[i], b[i]);
    return e;
}

void fp16_f4_add(fp16_f4_t r, const fp16_f4_t a, const fp16_f4_t b)
{
    for (int i = 0; i < 4; i++) fp_add(r[i], a[i], b[i]);
}

void fp16_f4_sub(fp16_f4_t r, const fp16_f4_t a, const fp16_f4_t b)
{
    for (int i = 0; i < 4; i++) fp_sub(r[i], a[i], b[i]);
}

void fp16_f4_neg(fp16_f4_t r, const fp16_f4_t a)
{
    for (int i = 0; i < 4; i++) fp_neg(r[i], a[i]);
}

void fp16_f4_hlv(fp16_f4_t r, const fp16_f4_t a)
{
    for (int i = 0; i < 4; i++) fp_hlv_local(r[i], a[i]);
}

void fp16_f4_mul_fp(fp16_f4_t r, const fp16_f4_t a, const fp_t s)
{
    for (int i = 0; i < 4; i++) fp_mul(r[i], a[i], s);
}

/* (a0 + a1 v + a2 v^2 + a3 v^3) * v^-1 = a1 + a2 v + a3 v^2 + (a0/2) v^3. */
void fp16_f4_mul_vinv(fp16_f4_t r, const fp16_f4_t a)
{
    fp_t top;
    fp_hlv_local(top, a[0]);
    fp_copy(r[0], a[1]);
    fp_copy(r[1], a[2]);
    fp_copy(r[2], a[3]);
    fp_copy(r[3], top);
}

void fp16_f4_mul(fp16_f4_t r, const fp16_f4_t a, const fp16_f4_t b)
{
    fp_t ta[4], tb[4], tr[4];
    f4_to_t4(ta, a);
    f4_to_t4(tb, b);
    t4_mul(tr, ta, tb);
    t4_to_f4(r, tr);
}

void fp16_f4_sqr(fp16_f4_t r, const fp16_f4_t a)
{
    fp_t ta[4], tr[4];
    f4_to_t4(ta, a);
    t4_sqr(tr, ta);
    t4_to_f4(r, tr);
}

void fp16_f4_norm_fp(fp_t r, const fp16_f4_t a)
{
    fp_t ta[4], n2[2], s0, s1, two_s1;
    f4_to_t4(ta, a);
    t4_norm(n2, ta);
    fp_sqr(s0, n2[0]);
    fp_sqr(s1, n2[1]);
    fp_add(two_s1, s1, s1);
    fp_sub(r, s0, two_s1);
}
