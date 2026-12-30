/*
 * Fp16 = Fp[w]/(w^16 - 2) for the KSS16 curve (ELIPS_CURVE_KSS16 only).
 *
 * Storage is flat: an fp16_t is sixteen contiguous fp_t coefficients of
 * 1, w, ..., w^15, with w^16 = 2.  Multiplication, squaring, norm and
 * inversion evaluate it through the 4-level quadratic Karatsuba tower
 *
 *   Fp -> Fp2 = Fp[u]/(u^2 - 2)    (u = w^8)
 *      -> Fp4 = Fp2[v]/(v^2 - u)   (v = w^4)
 *      -> Fp8 = Fp4[z]/(z^2 - v)   (z = w^2)
 *      -> Fp16 = Fp8[w]/(w^2 - z)
 *
 * which maps to the flat basis by 4-bit index bit-reversal (0 basis-change
 * multiplications; 81 fp_mul for fp16_mul, 54 for fp16_sqr, 134 + 1 fp_inv
 * for fp16_inv).
 *
 * Every routine tolerates aliasing of output with input.
 *
 * Only compiled for KSS16: including this header under another curve is an
 * error, because the constants below come from kss16_params.h.
 */
#ifndef ELIPS_FP16_H
#define ELIPS_FP16_H

#if !defined(ELIPS_CURVE_KSS16) && !defined(ELIPS_FAMILY_KSS16)
#  error "elips/fp16.h is only available when ELIPS_CURVE_KSS16 is selected"
#endif

#include "elips/fp.h"

typedef fp_t fp16_t[16];

/* The Fp2 subfield element c0 + c8*u, as the two coefficients at positions
 * 0 and 8.  fp16_to_fp2 / fp2_to_fp16 move between an fp2_t and an fp16_t;
 * note the Fp2 here is Fp[u]/(u^2-2), NOT the Fp[u]/(u^2+1) of the BLS/BN
 * tower, so the fp2_t type is reinterpreted, not reused. */
typedef fp_t fp16_f2_t[2];

/* Quartic-twist subfield element c0 + c1 v + c2 v^2 + c3 v^3 in
 * Fp4 = Fp[v]/(v^4 - 2) (v = w^4). */
typedef fp_t fp16_f4_t[4];

void fp16_set_zero(fp16_t r);
void fp16_set_one(fp16_t r);
void fp16_copy(fp16_t r, const fp16_t a);
void fp16_add(fp16_t r, const fp16_t a, const fp16_t b);
void fp16_sub(fp16_t r, const fp16_t a, const fp16_t b);
void fp16_neg(fp16_t r, const fp16_t a);
void fp16_mul(fp16_t r, const fp16_t a, const fp16_t b);
void fp16_sqr(fp16_t r, const fp16_t a);
/* Multiply by the scalar fp element s (Montgomery form), coefficient-wise. */
void fp16_mul_fp(fp16_t r, const fp16_t a, const fp_t s);
int  fp16_is_zero(const fp16_t a);
int  fp16_is_one(const fp16_t a);
int  fp16_eq(const fp16_t a, const fp16_t b);

/* The p-power Frobenius: r[i] = a[i]^p * FRO_G[i] with the power folded into
 * the constant, i.e. coefficient i of r is a[i] * ELIPS_FRO_G[i] (ELIPS_FRO_G
 * already contains the Frobenius of the coefficients).  See kss16_params.h. */
void fp16_frobenius(fp16_t r, const fp16_t a);
/* The p^2 Frobenius, used by fp16_inv. */
void fp16_frobenius2(fp16_t r, const fp16_t a);
/* The p^8 Frobenius: r[i] = a[i] * ELIPS_FRO8_G[i] (p^8 = 1 mod 16). */
void fp16_frobenius8(fp16_t r, const fp16_t a);

/* Tower conjugate-norm inversion descending Fp16 -> Fp8 -> Fp4 -> Fp2 -> Fp
 * (134 fp_mul + 1 fp_inv).  Returns zero when a is zero. */
void fp16_inv(fp16_t r, const fp16_t a);

/* r = a^e, e little-endian limbs of ebits bits.  Public exponent only. */
void fp16_exp(fp16_t r, const fp16_t a, const limb_t *e, int ebits);

/* Multiply in Fp16 by the quartic-twist embedding constants PSI_X = w^2 and
 * PSI_Y = w^3 from kss16_params.h, mapping E'(Fp4): y^2 = x^3 + v^-1 x
 * (v = w^4) into E(Fp16): Y^2 = X^3 + X via psi(x, y) = (x w^2, y w^3). */
void fp16_mul_psi_x(fp16_t r, const fp16_t a);
void fp16_mul_psi_y(fp16_t r, const fp16_t a);

/* Fp16/Fp2 norm: N(a) = prod_{j=0..7} fro^{2j}(a), an element of Fp2
 * returned as two fp_t in Montgomery form (c0, c8). */
void fp16_norm_fp2(fp16_f2_t r, const fp16_t a);

/* Fast squaring in the cyclotomic subgroup G_{Phi_16}(p) = {a : a^(p^8+1) = 1}
 * (36 fp_mul: two Fp8 squarings, zero general multiplications). */
void fp16_sqr_cyc(fp16_t r, const fp16_t a);

/* Multiply f in Fp16 by a sparse Miller line L = l0 + l1*w + l3*w^3 with
 * l0, l1, l3 in Fp4 = Fp[w^4] and zero w^2 term (72 fp_mul). */
void fp16_mul_sparse_013(fp16_t r, const fp16_t f,
                         const fp16_f4_t l0, const fp16_f4_t l1,
                         const fp16_f4_t l3);

/* Arithmetic on Fp4 = Fp[v]/(v^4 - 2) (v = w^4) for the quartic twist E'(Fp4). */
void fp16_f4_set_zero(fp16_f4_t r);
void fp16_f4_set_one(fp16_f4_t r);
void fp16_f4_copy(fp16_f4_t r, const fp16_f4_t a);
int  fp16_f4_is_zero(const fp16_f4_t a);
int  fp16_f4_eq(const fp16_f4_t a, const fp16_f4_t b);
void fp16_f4_add(fp16_f4_t r, const fp16_f4_t a, const fp16_f4_t b);
void fp16_f4_sub(fp16_f4_t r, const fp16_f4_t a, const fp16_f4_t b);
void fp16_f4_neg(fp16_f4_t r, const fp16_f4_t a);
void fp16_f4_hlv(fp16_f4_t r, const fp16_f4_t a);
void fp16_f4_mul_fp(fp16_f4_t r, const fp16_f4_t a, const fp_t s);
/* Multiply by v^-1 = 1/2 v^3 in Fp4 (0 fp_mul). */
void fp16_f4_mul_vinv(fp16_f4_t r, const fp16_f4_t a);
void fp16_f4_mul(fp16_f4_t r, const fp16_f4_t a, const fp16_f4_t b);
void fp16_f4_sqr(fp16_f4_t r, const fp16_f4_t a);
/* Full field norm N_{Fp4/Fp}(a) in Fp (6 fp_mul). */
void fp16_f4_norm_fp(fp_t r, const fp16_f4_t a);

#endif /* ELIPS_FP16_H */
