/*
 * Ate pairing on KSS16: group law on E(Fp16), Miller loop, final
 * exponentiation.  See include/elips/kss16_pairing.h.
 *
 * Miller loop
 * -----------
 * Textbook affine Miller over E(Fp16), exactly as the Python oracle
 * tools/reference/kss16_ref.py computes it: running point R starts at Q,
 * f starts at 1, and for each bit of m = t-1 (from the second-most
 * significant down):
 *
 *     f = f^2 * l_{R,R}(P) / v_{2R}(P);   R = 2R
 *     if bit: f = f * l_{R,Q}(P) / v_{R+Q}(P);  R = R + Q
 *
 * with l_{A,B}(P) = yP - yA - lambda (xP - xA) and v_{A+B}(P) = xP - x_{A+B}.
 * Every step costs one Fp16 inversion (for lambda and the division by v);
 * the reference implementation does the same, so the C and Python values are
 * directly comparable.  The l/v-split optimisation (one inversion at the end
 * instead of one per step) is a pure optimisation that leaves the value
 * unchanged only up to Fp16 factors killed by the final exponentiation; it is
 * applied in a second step once the plain loop is verified against the
 * oracle, so any discrepancy is attributable to the loop itself.
 *
 * Final exponentiation
 * --------------------
 * (p^16-1)/r = (p^8-1) * h with h = (p^8+1)/r = ELIPS_HARD_EXP (r | p^8+1 by
 * the embedding degree).  Easy part: f^(p^8-1) = fro8(f) * f^-1 -- one Fp16
 * inversion plus the coefficient-wise p^8 Frobenius.  Hard part:
 * square-and-multiply by h.
 */
#include "elips/kss16_pairing.h"
#include "elips/random.h"
#include <string.h>

void ep16_dbl(ep16_t *r, const ep16_t *p);   /* used by ep16_add (P == Q case) */

/* --- group law on E(Fp16): affine formulas for y^2 = x^3 + a x, a = 1 -----
 *
 * Points are stored in homogeneous projective coords (X:Y:Z) with the
 * invariant Z = 1 (affine), so that the Miller loop can read x and y
 * directly and the projective equality test ep16_eq stays valid.
 * Addition and doubling therefore use the plain affine formulas and cost
 * one Fp16 inversion each; batching inversions (Montgomery's trick) inside
 * ep16_mul would be faster but changes intermediate values, so it is left
 * as a future optimisation.  All exceptional cases (infinity, P == -Q,
 * P == Q, doubling the point at infinity) are handled explicitly, which
 * makes the formulas complete for every input pair. */

void ep16_set_infinity(ep16_t *r)
{
    fp16_set_zero(r->x);
    fp16_set_one(r->y);
    fp16_set_zero(r->z);
}

int ep16_is_infinity(const ep16_t *p)
{
    return fp16_is_zero(p->z);
}

void ep16_copy(ep16_t *r, const ep16_t *p)
{
    fp16_copy(r->x, p->x);
    fp16_copy(r->y, p->y);
    fp16_copy(r->z, p->z);
}

void ep16_neg(ep16_t *r, const ep16_t *p)
{
    fp16_copy(r->x, p->x);
    fp16_neg(r->y, p->y);
    fp16_copy(r->z, p->z);
}

void ep16_from_affine(ep16_t *r, const fp16_t x, const fp16_t y)
{
    fp16_copy(r->x, x);
    fp16_copy(r->y, y);
    fp16_set_one(r->z);
}

int ep16_to_affine(fp16_t x, fp16_t y, const ep16_t *p)
{
    if (ep16_is_infinity(p)) { fp16_set_zero(x); fp16_set_zero(y); return 0; }
    fp16_t zi;
    fp16_inv(zi, p->z);
    fp16_mul(x, p->x, zi);
    fp16_mul(y, p->y, zi);
    return 1;
}

/* a = 1 in Montgomery form for E(Fp16): y^2 = x^3 + x on KSS16. */
static void ep16_a(fp16_t out)
{
    fp16_set_zero(out);
    out[0][0] = 1;
    fp_mul(out[0], out[0], FP_R2);   /* 1 in Montgomery form */
}

void ep16_add(ep16_t *r, const ep16_t *p, const ep16_t *q)
{
    if (ep16_is_infinity(p)) { ep16_copy(r, q); return; }
    if (ep16_is_infinity(q)) { ep16_copy(r, p); return; }

    fp16_t dx, dy, lam, x3, y3, t;
    fp16_sub(dx, q->x, p->x);
    fp16_sub(dy, q->y, p->y);

    if (fp16_is_zero(dx)) {
        if (fp16_is_zero(dy)) {
            ep16_dbl(r, p);                          /* P == Q */
        } else {
            ep16_set_infinity(r);                     /* P == -Q */
        }
        return;
    }

    /* lambda = (y2 - y1) / (x2 - x1) */
    fp16_inv(t, dx);
    fp16_mul(lam, dy, t);
    /* x3 = lambda^2 - x1 - x2 */
    fp16_sqr(x3, lam);
    fp16_sub(x3, x3, p->x);
    fp16_sub(x3, x3, q->x);
    /* y3 = lambda (x1 - x3) - y1 */
    fp16_sub(y3, p->x, x3);
    fp16_mul(y3, lam, y3);
    fp16_sub(y3, y3, p->y);

    fp16_copy(r->x, x3);
    fp16_copy(r->y, y3);
    fp16_set_one(r->z);
}

void ep16_dbl(ep16_t *r, const ep16_t *p)
{
    if (ep16_is_infinity(p) || fp16_is_zero(p->y)) {
        ep16_set_infinity(r);                        /* O or 2-torsion */
        return;
    }

    fp16_t num, den, lam, x3, y3, x2, t;
    /* lambda = (3 x^2 + a) / (2 y), a = 1 */
    fp16_sqr(x2, p->x);
    fp16_add(num, x2, x2);
    fp16_add(num, num, x2);
    ep16_a(t);
    fp16_add(num, num, t);
    fp16_add(den, p->y, p->y);
    fp16_inv(t, den);
    fp16_mul(lam, num, t);
    /* x3 = lambda^2 - 2 x */
    fp16_sqr(x3, lam);
    fp16_sub(x3, x3, p->x);
    fp16_sub(x3, x3, p->x);
    /* y3 = lambda (x - x3) - y */
    fp16_sub(y3, p->x, x3);
    fp16_mul(y3, lam, y3);
    fp16_sub(y3, y3, p->y);

    fp16_copy(r->x, x3);
    fp16_copy(r->y, y3);
    fp16_set_one(r->z);
}

void ep16_mul(ep16_t *r, const ep16_t *p, const limb_t *k, int kbits)
{
    ep16_t acc, base;
    ep16_set_infinity(&acc);
    ep16_copy(&base, p);
    for (int i = kbits - 1; i >= 0; i--) {
        ep16_dbl(&acc, &acc);
        if ((k[i >> 6] >> (i & 63)) & 1)
            ep16_add(&acc, &acc, &base);
    }
    ep16_copy(r, &acc);
}

int ep16_on_curve(const ep16_t *p)
{
    if (ep16_is_infinity(p)) return 1;
    fp16_t x, y, lhs, rhs, t, a;
    if (!ep16_to_affine(x, y, p)) return 1;
    fp16_sqr(lhs, y);
    fp16_sqr(t, x);
    fp16_mul(rhs, t, x);               /* x^3 */
    ep16_a(a);
    fp16_mul(t, x, a);
    fp16_add(rhs, rhs, t);             /* x^3 + x */
    return fp16_eq(lhs, rhs);
}

/* (X1:Y1:Z1) == (X2:Y2:Z2) iff X1*Z2 == X2*Z1 and Y1*Z2 == Y2*Z1 -- same
 * convention as PT(eq) in ec_tmpl.h.  Two infinities compare equal; an
 * infinity never equals an affine point. */
int ep16_eq(const ep16_t *a, const ep16_t *b)
{
    fp16_t t0, t1;
    fp16_mul(t0, a->x, b->z);
    fp16_mul(t1, b->x, a->z);
    if (!fp16_eq(t0, t1)) return 0;
    fp16_mul(t0, a->y, b->z);
    fp16_mul(t1, b->y, a->z);
    return fp16_eq(t0, t1);
}

void ep16_frobenius(ep16_t *r, const ep16_t *p)
{
    fp16_frobenius(r->x, p->x);
    fp16_frobenius(r->y, p->y);
    fp16_frobenius(r->z, p->z);
}

void ep16_from_ep(ep16_t *r, const ep_t *p)
{
    fp16_set_zero(r->x);
    fp16_set_zero(r->y);
    fp16_set_zero(r->z);
    fp_copy(r->x[0], p->x);
    fp_copy(r->y[0], p->y);
    fp_copy(r->z[0], p->z);
}

/* --- Miller loop -----------------------------------------------------------
 * Affine, mirroring kss16_ref.py's miller() bit for bit: R affine in E(Fp16),
 * P affine (Fp coefficients lifted to Fp16).  One fp16_inv per line slope
 * and one per vertical division, exactly as the oracle. */
static void miller_step_dbl(fp16_t f, fp16_t Rx, fp16_t Ry,
                            const fp16_t px, const fp16_t py,
                            fp16_t nx, fp16_t ny)
{
    /* lambda = (3 xR^2 + a) / (2 yR), a = 1 */
    fp16_t x2, num, den, lam, a16;
    fp16_sqr(x2, Rx);
    fp16_add(num, x2, x2);
    fp16_add(num, num, x2);
    ep16_a(a16);
    fp16_add(num, num, a16);
    fp16_add(den, Ry, Ry);
    fp16_inv(lam, den);
    fp16_mul(lam, lam, num);

    /* x2pt = lam^2 - 2 xR, y2pt = lam (xR - x2pt) - yR */
    fp16_sqr(nx, lam);
    fp16_sub(nx, nx, Rx);
    fp16_sub(nx, nx, Rx);
    fp16_sub(ny, Rx, nx);
    fp16_mul(ny, ny, lam);
    fp16_sub(ny, ny, Ry);

    /* l = py - yR - lam (px - xR); v = px - x2pt */
    fp16_t l, v, t;
    fp16_sub(l, py, Ry);
    fp16_sub(t, px, Rx);
    fp16_mul(t, t, lam);
    fp16_sub(l, l, t);
    fp16_sub(v, px, nx);

    /* f = f^2 * l / v */
    fp16_sqr(f, f);
    fp16_mul(f, f, l);
    fp16_inv(t, v);
    fp16_mul(f, f, t);

    fp16_copy(Rx, nx);
    fp16_copy(Ry, ny);
}

static int miller_step_add(fp16_t f, fp16_t Rx, fp16_t Ry,
                           const fp16_t qx, const fp16_t qy,
                           const fp16_t px, const fp16_t py,
                           fp16_t nx, fp16_t ny)
{
    fp16_t dx, dy, lam, l, v, t;
    fp16_sub(dx, qx, Rx);
    fp16_sub(dy, qy, Ry);

    if (fp16_is_zero(dx)) {
        if (fp16_is_zero(dy)) {
            /* R == Q: tangent step without squaring f. */
            fp16_t x2, num, den, a16;
            fp16_sqr(x2, Rx);
            fp16_add(num, x2, x2);
            fp16_add(num, num, x2);
            ep16_a(a16);
            fp16_add(num, num, a16);
            fp16_add(den, Ry, Ry);
            if (fp16_is_zero(den)) {
                fp16_sub(l, px, Rx);
                fp16_mul(f, f, l);
                return 1;                            /* 2R = O */
            }
            fp16_inv(lam, den);
            fp16_mul(lam, lam, num);
            fp16_sqr(nx, lam);
            fp16_sub(nx, nx, Rx);
            fp16_sub(nx, nx, Rx);
            fp16_sub(ny, Rx, nx);
            fp16_mul(ny, ny, lam);
            fp16_sub(ny, ny, Ry);
            fp16_sub(l, py, Ry);
            fp16_sub(t, px, Rx);
            fp16_mul(t, t, lam);
            fp16_sub(l, l, t);
            fp16_sub(v, px, nx);
            fp16_mul(f, f, l);
            fp16_inv(t, v);
            fp16_mul(f, f, t);
            fp16_copy(Rx, nx);
            fp16_copy(Ry, ny);
            return 0;
        }
        /* R == -Q (always reached on the final bit of m = r in the Tate
         * pairing, where [r-1]P = -P and (-P) + P = O): the function with
         * divisor (-Q) + (Q) - 2(O) is the vertical line x_eval - x_Q, with
         * denominator v_O = 1. */
        fp16_sub(l, px, qx);
        fp16_mul(f, f, l);
        return 1;                                    /* R + Q = O */
    }

    fp16_inv(lam, dx);
    fp16_mul(lam, lam, dy);

    fp16_sqr(nx, lam);
    fp16_sub(nx, nx, Rx);
    fp16_sub(nx, nx, qx);
    fp16_sub(ny, Rx, nx);
    fp16_mul(ny, ny, lam);
    fp16_sub(ny, ny, Ry);

    fp16_sub(l, py, Ry);
    fp16_sub(t, px, Rx);
    fp16_mul(t, t, lam);
    fp16_sub(l, l, t);
    fp16_sub(v, px, nx);

    fp16_mul(f, f, l);
    fp16_inv(t, v);
    fp16_mul(f, f, t);

    fp16_copy(Rx, nx);
    fp16_copy(Ry, ny);
    return 0;
}

/* Generic Miller: f_{m, Q}(P), Q affine in E(Fp16), P affine (Fp-lifted),
 * m given as little-endian bits.  Binary loop from the second-highest bit. */
static void miller_generic(fp16_t f, const fp16_t qx, const fp16_t qy,
                           const fp16_t px, const fp16_t py,
                           const limb_t *m, int mbits)
{
    int top = mbits - 1;
    while (((m[top >> 6] >> (top & 63)) & 1) == 0) top--;

    fp16_t Rx, Ry, nx, ny;
    int r_inf = 0;
    fp16_copy(Rx, qx);
    fp16_copy(Ry, qy);
    fp16_set_one(f);

    for (int i = top - 1; i >= 0; i--) {
        if (r_inf) {
            fp16_sqr(f, f);
        } else {
            miller_step_dbl(f, Rx, Ry, px, py, nx, ny);
        }
        if ((m[i >> 6] >> (i & 63)) & 1) {
            if (r_inf) {
                fp16_copy(Rx, qx);
                fp16_copy(Ry, qy);
                r_inf = 0;
            } else {
                r_inf = miller_step_add(f, Rx, Ry, qx, qy, px, py, nx, ny);
            }
        }
    }
}

void kss16_miller(fp16_t f, const fp16_t qx, const fp16_t qy,
                  const fp_t px, const fp_t py)
{
    fp16_t px16, py16;
    fp16_set_zero(px16);
    fp16_set_zero(py16);
    fp_copy(px16[0], px);
    fp_copy(py16[0], py);
    /* m = t - 1: computed from ELIPS_TRACE by subtracting one, little-endian. */
    limb_t m[(ELIPS_TRACE_BITS + 63) / 64];
    for (int i = 0; i < (ELIPS_TRACE_BITS + 63) / 64; i++)
        m[i] = ELIPS_TRACE[i];
    limb_t borrow = 1;
    for (int i = 0; i < (ELIPS_TRACE_BITS + 63) / 64 && borrow; i++) {
        limb_t t = m[i] - borrow;
        borrow = (m[i] < borrow) ? 1 : 0;
        m[i] = t;
    }
    miller_generic(f, qx, qy, px16, py16, m, ELIPS_TRACE_BITS);
}

/* --- final exponentiation -------------------------------------------------- */

void kss16_final_exp(fp16_t r, const fp16_t f)
{
    /* easy: f^(p^8-1) = fro8(f) * f^-1 */
    fp16_t g, fi;
    fp16_frobenius8(g, f);
    fp16_inv(fi, f);
    fp16_mul(g, g, fi);
    /* hard: g^h, h = ELIPS_HARD_EXP = (p^8+1)/r */
    fp16_exp(r, g, ELIPS_HARD_EXP, ELIPS_HARD_BITS);
}

/* --- public API ------------------------------------------------------------ */

void kss16_g1_generator(ep_t *g)
{
    fp_copy(g->x, EP_GEN_X);
    fp_copy(g->y, EP_GEN_Y);
    fp_set_one(g->z);
}

void kss16_g2_generator(ep16_t *g)
{
    for (int i = 0; i < 16; i++) {
        fp_copy(g->x[i], EP2_GEN_X[i]);
        fp_copy(g->y[i], EP2_GEN_Y[i]);
    }
    fp16_set_one(g->z);
}

int kss16_g2_in_subgroup(const ep16_t *Q)
{
    if (ep16_is_infinity(Q)) return 0;
    /* [r]Q = O */
    ep16_t rQ;
    ep16_mul(&rQ, Q, ELIPS_ORDER, ELIPS_ORDER_BITS);
    if (!ep16_is_infinity(&rQ)) return 0;
    /* pi(Q) = [p]Q.  On KSS16, t - p = 1 (mod r), so p = t - 1 (mod r) and
     * [p]Q = [t-1]Q = [t]Q - Q. */
    ep16_t piQ, tQ, pmQ;
    ep16_frobenius(&piQ, Q);
    ep16_mul(&tQ, Q, ELIPS_TRACE, ELIPS_TRACE_BITS);
    ep16_neg(&pmQ, Q);
    ep16_add(&pmQ, &tQ, &pmQ);
    return ep16_eq(&piQ, &pmQ);
}

int kss16_pairing(fp16_t out, const ep_t *P, const ep16_t *Q)
{
    if (ep_is_infinity(P) || ep16_is_infinity(Q)) {
        fp16_set_one(out);
        return 0;
    }
    /* KSS16 is y^2 = x^3 + x: with ELIPS_CURVE_A = 1, ELIPS_CURVE_B = 0 the
     * template's group law is exactly this curve, so ep_on_curve and ep_mul
     * are valid.  P in E(Fp)[r]: [r]P = O (the G1 cofactor is (p+1-t)/r,
     * so there is no cheap endomorphism test on G1; the ladder is the check). */
    if (!ep_on_curve(P)) { fp16_set_one(out); return 0; }
    if (!ep_on_curve(P)) { fp16_set_one(out); return 0; }
    ep_t rP;
    ep_mul(&rP, P, ELIPS_ORDER, ELIPS_ORDER_BITS);
    if (!ep_is_infinity(&rP)) { fp16_set_one(out); return 0; }
    if (!ep16_on_curve(Q)) { fp16_set_one(out); return 0; }
    if (!kss16_g2_in_subgroup(Q)) { fp16_set_one(out); return 0; }
    if (!ep16_on_curve(Q)) { fp16_set_one(out); return 0; }
    if (!kss16_g2_in_subgroup(Q)) { fp16_set_one(out); return 0; }

    fp_t px, py;
    if (!ep_to_affine(px, py, P)) { fp16_set_one(out); return 0; }
    fp16_t qx, qy;
    if (!ep16_to_affine(qx, qy, Q)) { fp16_set_one(out); return 0; }

    fp16_t f;
    kss16_miller(f, qx, qy, px, py);
    kss16_final_exp(out, f);
    return 1;
}

int kss16_tate_pairing(fp16_t out, const ep_t *P, const ep16_t *Q)
{
    /* Reduced Tate pairing f_{r,P}(Q)^((p^16-1)/r): Miller over r with the
     * running point P (embedded in E(Fp16)) evaluated at Q's Fp16 coords. */
    if (ep_is_infinity(P) || ep16_is_infinity(Q)) {
        fp16_set_one(out);
        return 0;
    }
    if (!ep_on_curve(P)) { fp16_set_one(out); return 0; }
    ep_t rP;
    ep_mul(&rP, P, ELIPS_ORDER, ELIPS_ORDER_BITS);
    if (!ep_is_infinity(&rP)) { fp16_set_one(out); return 0; }
    if (!ep16_on_curve(Q)) { fp16_set_one(out); return 0; }
    if (!kss16_g2_in_subgroup(Q)) { fp16_set_one(out); return 0; }

    ep16_t Pe;
    ep16_from_ep(&Pe, P);
    (void)Pe;
    fp_t ppa, ppb;
    fp16_t qx, qy;
    ep_to_affine(ppa, ppb, P);
    ep16_to_affine(qx, qy, Q);
    fp16_t px16, py16;
    fp16_set_zero(px16);
    fp16_set_zero(py16);
    fp_copy(px16[0], ppa);
    fp_copy(py16[0], ppb);

    fp16_t f;
    miller_generic(f, px16, py16, qx, qy, ELIPS_ORDER, ELIPS_ORDER_BITS);
    kss16_final_exp(out, f);
    return 1;
}
