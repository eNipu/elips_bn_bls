/*
 * Ate pairing on the KSS16 curve (ELIPS_CURVE_KSS16 only).
 *
 * KSS16 (Kachisa-Schaefer-Scott, k = 16) differs from the BLS12/BN curves the
 * rest of this library serves in one structural way: 6 does not divide 16, so
 * there is no sextic twist over Fp2 like the one BLS/BN use.  Instead,
 * 16/4 = 4 gives a quartic twist over Fp4 = Fp[v]/(v^4 - 2) (v = w^4):
 * E': y^2 = x^3 + v^-1 x (v^-1 = 1/2 v^3), embedded into E(Fp16) by
 * psi(x, y) = (x w^2, y w^3) onto ker(pi - [p]) <= E(Fp16)[r] -- see
 * kss16_params.h (PSI_X/PSI_Y) and tools/kss16_gen.c.  The pairing itself runs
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
 * in E(Fp).  For Q in the quartic-twist image psi(E'(Fp4)), runs in
 * homogeneous projective coordinates on E'(Fp4) over the signed NAF of t - 1
 * with sparse (0, 1, 3) line evaluations (zero inversions; agrees with the
 * affine loop up to an Fp8* factor killed by kss16_final_exp). */
void kss16_miller(fp16_t f, const fp16_t qx, const fp16_t qy,
                  const fp_t px, const fp_t py);

/* Vercauteren 35-bit optimal ate Miller loop exploiting x + p - 2 p^5 = 0
 * (mod r): 35 doublings + 4 additions on E'(Fp4), plus one chord and one
 * conjugated tangent line (zero inversions). */
void kss16_opt_ate_miller(fp16_t f, const fp16_t qx, const fp16_t qy,
                          const fp_t px, const fp_t py);

/* f^((p^16-1)/r) = (fro8(f)*f^-1)^((p^8+1)/r) exactly, via 8-stream base-p
 * Frobenius Shamir multi-exponentiation and 36-mul cyclotomic squaring. */
void kss16_final_exp(fp16_t r, const fp16_t f);

/* The full plain ate pairing e(P, Q) = f_{t-1,Q}(P)^((p^16-1)/r) in mu_r.
 *
 * Returns 0 and leaves the result at one if either input is the identity or
 * fails its subgroup check. */
int kss16_pairing(fp16_t out, const ep_t *P, const ep16_t *Q);

/* Vercauteren's 35-bit optimal ate pairing on KSS16 (x + p - 2 p^5 = 0 mod r).
 * Bilinear, non-degenerate into mu_r, related to kss16_pairing by the exact
 * compile-time power ELIPS_OPT_ATE_RATIO:
 *   kss16_opt_ate_pairing(P, Q) == kss16_pairing(P, Q)^ELIPS_OPT_ATE_RATIO. */
int kss16_opt_ate_pairing(fp16_t out, const ep_t *P, const ep16_t *Q);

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

/* Subgroup checks.  For P in E(Fp)[r], [r]P = O via ep_mul.  For Q, verifies
 * Q = psi(Q') on the quartic twist E'(Fp4): y^2 = x^3 + v^-1 x, clears the
 * 2-torsion factor by 2-descent (N_{Fp4/Fp}(x') a non-zero square mod p), and
 * checks the 35-bit Frobenius relation [x]Q' + pi_tilde(Q') = [2]pi_tilde^5(Q')
 * in projective Fp4 coordinates (zero inversions). */
int kss16_g2_in_subgroup(const ep16_t *Q);

#endif /* ELIPS_KSS16_PAIRING_H */
