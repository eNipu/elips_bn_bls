/*
 * Fp16 = Fp[w]/(w^16 - 2) for the KSS16 curve (ELIPS_CURVE_KSS16 only).
 *
 * The tower is flat: an fp16_t is sixteen contiguous fp_t coefficients of
 * 1, w, ..., w^15, with w^16 = 2.  The subfield Fp2 = Fp[w^8] = Fp[u]/(u^2-2)
 * is the coefficients at even positions 8 apart -- c[0] + c[8] u -- and the
 * p^2 Frobenius fixes it, which is what makes Fp16/Fp2 inversion cheap.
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

/* Inversion via the Fp16/Fp2 norm:  a^-1 = fro2(a) * fro4(a) * fro8(a) *
 * a^(p^2-1 ... ) -- concretely prod_{j=1..7} fro^{2j}(a) is the norm into
 * Fp2, then one Fp2 inversion.  One fp16 exponentiation is avoided entirely:
 * the norm product is 7 Frobenius applications and 6 fp16 multiplies, and
 * the Fp2 inversion is 2 fp muls + 1 fp inv. */
void fp16_inv(fp16_t r, const fp16_t a);

/* r = a^e, e little-endian limbs of ebits bits.  Public exponent only. */
void fp16_exp(fp16_t r, const fp16_t a, const limb_t *e, int ebits);

/* Multiply by the twist-embedding constants PSI_X / PSI_Y from
 * kss16_params.h (w^-4 and w^-6). */
void fp16_mul_psi_x(fp16_t r, const fp16_t a);
void fp16_mul_psi_y(fp16_t r, const fp16_t a);

/* Fp16/Fp2 norm: N(a) = prod_{j=0..7} fro^{2j}(a), an element of Fp2
 * returned as two fp_t in Montgomery form (c0, c8). */
void fp16_norm_fp2(fp16_f2_t r, const fp16_t a);

#endif /* ELIPS_FP16_H */
