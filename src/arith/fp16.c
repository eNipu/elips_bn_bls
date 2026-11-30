/*
 * Fp16 = Fp[w]/(w^16 - 2) arithmetic for the KSS16 curve.
 * See include/elips/fp16.h.
 *
 * Multiplication is schoolbook over the 16 coefficients with the reduction
 * w^16 = 2 folded in at the end: the 31-coefficient product is accumulated
 * into 31 fp_t of scratch, then the top 15 are multiplied by 2 and added into
 * the low 16.  The accumulation is done coefficient-wise (outer loop over the
 * running sum, inner over the operands) rather than as 256 separate fp_mul
 * into slots, because fp_mul does not accumulate: t[k] += a[i]*b[j] needs a
 * mul followed by an add, so the product terms are collected into a temporary
 * and added.  The cost is 256 fp muls + 255 fp adds + the linear reduction.
 *
 * Frobenius: p = 16q + 13, so w^p = 2^q w^13 and w^(ip) = G[i] w^((13i) mod 16)
 * with G[i] = 2^(iq + (13i)//16) mod p, precomputed in Montgomery form in
 * kss16_params.h (ELIPS_FRO_G).  Because Fp coefficients are fixed by the
 * Frobenius, applying it to a general element is 16 fp muls, one per
 * coefficient, plus a permutation of the coefficients -- no exponentiation.
 */
#include "elips/fp16.h"
#include <string.h>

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
    fp_t t[31], p;
    memset(t, 0, sizeof t);

    for (int i = 0; i < 16; i++) {
        for (int j = 0; j < 16; j++) {
            fp_mul(p, a[i], b[j]);
            fp_add(t[i + j], t[i + j], p);
        }
    }
    /* Fold w^k = 2 w^(k-16) for k = 30 down to 16. */
    fp_t two;
    fp_set_zero(two);
    two[0] = 2;
    fp_mul(two, two, FP_R2);            /* 2 in Montgomery form: raw limb * R^2, one REDC */
    for (int k = 30; k >= 16; k--) {
        fp_mul(p, t[k], two);
        fp_add(t[k - 16], t[k - 16], p);
        fp_set_zero(t[k]);
    }
    for (int i = 0; i < 16; i++) fp_copy(r[i], t[i]);
}

void fp16_sqr(fp16_t r, const fp16_t a)
{
    /* A dedicated squaring would save the 120 off-diagonal products that
     * appear twice; deferred with fp_sqr, same reasoning. */
    fp16_mul(r, a, a);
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

void fp16_frobenius8(fp16_t r, const fp16_t a)
{
    for (int i = 0; i < 16; i++)
        fp_mul(r[i], a[i], ELIPS_FRO8_G[i]);
}

void fp16_norm_fp2(fp16_f2_t r, const fp16_t a)
{
    /* N(a) = a^(1 + p^2 + ... + p^14) lies in Fp2 = Fp[w^8].
     *
     * Write 1 + p^2 + ... + p^14 = (1 + p^2 + p^4 + p^6)(1 + p^8), so with
     * B = a * fro2(a) * fro4(a) * fro6(a) we get N(a) = B * fro8(B): four
     * Frobenius applications and four fp16 muls, and the product lands in
     * Fp2 (coefficients outside {0,8} cancel exactly). */
    fp16_t b, f;
    fp16_copy(b, a);
    fp16_copy(f, a);
    for (int j = 1; j < 4; j++) {
        fp16_frobenius2(f, f);
        fp16_mul(b, b, f);
    }
    fp16_t b8;
    fp16_frobenius8(b8, b);
    fp16_mul(b, b, b8);
    fp_copy(r[0], b[0]);
    fp_copy(r[1], b[8]);
}

void fp16_inv(fp16_t r, const fp16_t a)
{
    if (fp16_is_zero(a)) {
        fp16_set_zero(r);
        return;
    }
    /* a^-1 = cofactor * N(a)^-1 where cofactor = prod_{j=1..7} fro^{2j}(a)
     * and N(a) is the Fp16/Fp2 norm.  N(a)^-1 for c0 + c1 u (u = w^8,
     * u^2 = 2) is (c0 - c1 u)/(c0^2 - 2 c1^2), an Fp2 element, so the final
     * step is one sparse fp16 multiply by n0 + n1 w^8:
     *
     *   r[k] = cof[k]*n0 + cof[k-8]*n1 (k >= 8)  +  2*cof[k+8]*n1 (k < 8)
     *
     * the factor 2 coming from w^16 = 2 when the w^8 term wraps. */
    fp16_f2_t n;
    fp16_norm_fp2(n, a);

    fp_t c0, c1, den, deninv, t, two;
    fp_copy(c0, n[0]);
    fp_copy(c1, n[1]);
    fp_set_zero(two);
    two[0] = 2;
    fp_mul(two, two, FP_R2);            /* 2 in Montgomery form */
    fp_sqr(t, c1);
    fp_t c1sq;
    fp_mul(c1sq, t, two);              /* 2 c1^2 */
    fp_sqr(t, c0);
    fp_sub(den, t, c1sq);              /* c0^2 - 2 c1^2 */
    fp_inv(deninv, den);

    fp_t n0, n1;
    fp_mul(n0, c0, deninv);
    fp_mul(n1, c1, deninv);
    fp_neg(n1, n1);

    fp16_t cof, f;
    fp16_frobenius2(f, a);
    fp16_copy(cof, f);
    for (int j = 2; j < 8; j++) {
        fp16_frobenius2(f, f);
        fp16_mul(cof, cof, f);
    }
    for (int k = 0; k < 16; k++) {
        fp_mul(r[k], cof[k], n0);
        fp_t u;
        if (k >= 8)      fp_mul(u, cof[k - 8], n1);
        else             fp_mul(u, cof[k + 8], n1), fp_mul(u, u, two);
        fp_add(r[k], r[k], u);
    }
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

void fp16_mul_psi_x(fp16_t r, const fp16_t a)
{
    fp16_t t;
    for (int i = 0; i < 16; i++) fp_mul(t[i], a[i], PSI_X[i]);
    fp16_copy(r, t);
}

void fp16_mul_psi_y(fp16_t r, const fp16_t a)
{
    fp16_t t;
    for (int i = 0; i < 16; i++) fp_mul(t[i], a[i], PSI_Y[i]);
    fp16_copy(r, t);
}
