/*
 * Ate pairing on the KSS16 curve (ELIPS_CURVE_KSS16 only).
 *
 * KSS16 (Kachisa-Schaefer-Scott, k = 16) differs from the BLS12/BN curves the
 * rest of this library serves in one structural way: 6 does not divide 16, so
 * there is no sextic twist with a small Fp2 parameter like the one BLS/BN use.
 * There IS a quartic twist (16/4 = 4): E': y^2 = x^3 + u x over Fp2 with
 * u = w^8 (u^2 = 2), embedded into E(Fp16) by psi(x, y) = (x w^-4, y w^-6)
 * -- see kss16_params.h (PSI_X/PSI_Y) and tools/kss16_gen.c, which generates
 * G2 on E'(Fp2) by clearing the twist cofactor.  The pairing itself runs
 * directly in E(Fp16)[r] on ker(pi - [p]), with the Miller loop over E(Fp16)
 * and the G1 argument P evaluated into the line function.  The target group
 * is the order-r subgroup mu_r of Fp16*.
 *
 *   e(P, Q) = f_{t-1, Q}(P)^((p^16 - 1)/r)
 *
 * with P in E(Fp)[r], Q in ker(pi - [p]) <= E(Fp16)[r], and t the trace of
 * Frobenius.  KSS16 has t - p = 1 (mod r), so the loop parameter t-1 is also
 * p mod r, which is what makes this the ate (not just Tate) pairing and what
 * makes it non-degenerate on this eigenspace (Hess's theorem): the ate pairing
 * f_{t-1,Q}(P) is non-trivial because pi acts as [p] on Q and p = t-1 mod r.
 *
 * The final exponentiation splits exactly as
 *
 *   (p^16 - 1)/r = (p^8 - 1) * (p^8 + 1)/r
 *
 * (r | p^8 + 1 by the embedding degree), with the easy part done as
 * f^(p^8-1) = fro8(f) * f^-1 -- one Fp16 inversion -- and the hard part by
 * square-and-multiply with the precomputed exponent ELIPS_HARD_EXP.
 *
 * Points: ep16_t is a point of E(Fp16): y^2 = x^3 + x in homogeneous
 * projective coordinates over fp16_t.  G1 points are ordinary ep_t from
 * elips/ec.h; they embed into E(Fp16) coefficient-wise for evaluation.
 */
#ifndef ELIPS_KSS16_PAIRING_H
#define ELIPS_KSS16_PAIRING_H

#if !defined(ELIPS_CURVE_KSS16) && !defined(ELIPS_FAMILY_KSS16)
#  error "elips/kss16_pairing.h is only available when ELIPS_CURVE_KSS16 is selected"
#endif

#include "elips/fp16.h"
#include "elips/ec.h"

/* A point of E over Fp16, homogeneous projective (x = X/Z, y = Y/Z). */
typedef struct { fp16_t x, y, z; } ep16_t;

/* --- group law on E(Fp16), complete RCB formulas for a = 0 --------------- */
void ep16_set_infinity(ep16_t *r);
int  ep16_is_infinity(const ep16_t *p);
void ep16_copy(ep16_t *r, const ep16_t *p);
void ep16_neg(ep16_t *r, const ep16_t *p);
void ep16_dbl(ep16_t *r, const ep16_t *p);
void ep16_add(ep16_t *r, const ep16_t *p, const ep16_t *q);
void ep16_from_affine(ep16_t *r, const fp16_t x, const fp16_t y);
int  ep16_to_affine(fp16_t x, fp16_t y, const ep16_t *p);  /* 0 if infinity */
void ep16_mul(ep16_t *r, const ep16_t *p, const limb_t *k, int kbits);
int  ep16_on_curve(const ep16_t *p);
int  ep16_eq(const ep16_t *a, const ep16_t *b);

/* Fp16 square root (Tonelli-Shanks over the 5411-bit extension; a square
 * root exists iff the argument is a square, which fp16_is_square tests via
 * the Euler criterion).  Returns 0 if a has no square root. */
int  fp16_sqrt(fp16_t r, const fp16_t a);
int  fp16_is_square(const fp16_t a);

/* The p-power Frobenius on E(Fp16): (x, y) -> (x^p, y^p). */
void ep16_frobenius(ep16_t *r, const ep16_t *p);

/* Embed a G1 point P in E(Fp)[r] into E(Fp16) (coefficients 0 only). */
void ep16_from_ep(ep16_t *r, const ep_t *p);

/* --- pairing --------------------------------------------------------------- */

/* Miller loop only, no final exponentiation.  Q affine in E(Fp16), P affine
 * in E(Fp).  Returns f_{t-1,Q}(P) in Fp16. */
void kss16_miller(fp16_t f, const fp16_t qx, const fp16_t qy,
                  const fp_t px, const fp_t py);

/* f^((p^16-1)/r) exactly, by the easy/hard split above.  Slow reference
 * path is fp16_exp by (p^16-1)/r directly; this is the fast one. */
void kss16_final_exp(fp16_t r, const fp16_t f);

/* The full ate pairing e(P, Q) in mu_r <= Fp16*.
 *
 * Returns 0 and leaves the result at one if either input is the identity or
 * fails its subgroup check (P: [r]P = O via the curve cofactor-free check
 * ep_in_subgroup equivalent; Q: pi(Q) = [p]Q and [r]Q = O), so a caller that
 * ignores the return value gets a useless answer rather than a wrong one. */
int kss16_pairing(fp16_t out, const ep_t *P, const ep16_t *Q);

/* The reduced Tate pairing f_{r,P}(Q)^((p^16-1)/r), used as an independent
 * cross-check of the ate value in the tests: the two agree up to the
 * standard relation e_ate(P,Q)^? -- concretely the test checks
 * e_ate(P,Q)^r == 1 and bilinearity, and cross-checks Miller values against
 * the Python oracle. */
int kss16_tate_pairing(fp16_t out, const ep_t *P, const ep16_t *Q);

/* Generators: G1 in E(Fp)[r] (same role as ep_generator), G2 in
 * ker(pi - [p]) <= E(Fp16)[r].  Values verified at generation time by
 * tools/kss16_gen and stored in kss16_params.h. */
void kss16_g1_generator(ep_t *g);
void kss16_g2_generator(ep16_t *g);

/* Subgroup checks.  ep_in_subgroup works unchanged for P in E(Fp)[r]
 * (KSS16's G1 cofactor is (p+1-t)/r, so the endomorphism test does NOT
 * apply; the check is [r]P = O via a plain ladder -- see the note in
 * kss16_pairing.c).  For Q the check is pi(Q) = [p]Q plus [r]Q = O. */
int kss16_g2_in_subgroup(const ep16_t *Q);

#endif /* ELIPS_KSS16_PAIRING_H */
