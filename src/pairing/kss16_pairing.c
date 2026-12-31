/*
 * Plain ate, Vercauteren 35-bit optimal ate, and reduced Tate pairings on
 * KSS16 (ELIPS_CURVE_KSS16).  See include/elips/kss16_pairing.h,
 * MATHEMATICS.md Sections 1.2, 4.4 & 5.3, and tools/reference/kss16_ref.py.
 *
 * Quartic-twist projective Miller loop
 * ------------------------------------
 * G2 = ker(pi - [p]) <= E(Fp16)[r] is the image under psi(x', y') =
 * (x' w^2, y' w^3) of the quartic twist E'(Fp4): y'^2 = x'^3 + v^-1 x' over
 * Fp4 = Fp[v]/(v^4 - 2) (v = w^4, v^-1 = 1/2 v^3).
 *
 * Writing T' = (X : Y : Z) in homogeneous projective coordinates on E'(Fp4)
 * (x' = X/Z, y' = Y/Z, curve Y^2 Z = X^3 + v^-1 X Z^2), an affine chord or
 * tangent of twist slope lam' lifts to slope lam_16 = lam' * w on E(Fp16), so
 * evaluating the untwisted line at P = (xP, yP) in E(Fp)[r] gives
 *
 *     l(P) = yP + (-lam' * xP) * w + (lam' * x' - y') * w^3.
 *
 * Clearing the Fp4 denominator scales l(P) by an element of Fp4* <= Fp8*, and
 * every vertical line xP - x' w^2 also lies in Fp8 = Fp[w^2].  Because the
 * easy part of the final exponentiation raises to p^8 - 1, every non-zero
 * Fp8 factor vanishes identically.  The cleared line L = L0 + L1*w + L3*w^3
 * has zero w^2 term and multiplies into the accumulator in 72 fp_mul via
 * fp16_mul_sparse_013, with zero inversions across the entire Miller loop.
 *
 * Optimal ate pairing (35-bit loop)
 * ---------------------------------
 * On KSS16, p = 2/35 x^5 + 41/35 x (mod r) and p^5 = 1/35 x^5 + 38/35 x
 * (mod r), giving the exact relation
 *
 *     x + p - 2 p^5 = 0 (mod r)
 *
 * for the 35-bit mother parameter x = 2^35 - 2^32 - 2^18 + 2^8 + 1 (Hamming
 * weight 5).  On G2, [p]Q = pi(Q) and [p^5]Q = pi^5(Q), so [x]Q' + pi~(Q') =
 * [2]pi~^5(Q') on E'(Fp4), and the optimal ate Miller function is
 *
 *     F_opt(P) = f_{x, Q'}(P) * l_{[x]Q', pi~(Q')}(P) * fro8(l_{pi~^5(Q'), pi~^5(Q')}(P))
 *
 * using (A / B)^(p^8 - 1) = (A * fro8(B))^(p^8 - 1) to invert the tangent
 * line by odd-coefficient sign flip (zero inversions).
 *
 * Fast subgroup membership on E'(Fp4)
 * -----------------------------------
 * In Z[zeta_16], gcd(Norm(x + zeta_16 - 2 zeta_16^5), #E'(Fp4)) = 2*r and
 * v_2(#E'(Fp4)) = 1, so ker([x] + pi~ - [2]pi~^5) on E'(Fp4) is {O, (0,0)} + G2.
 * By 2-descent on y^2 = x(x^2 + v^-1), since N_{Fp4/Fp}(v^-1) = (-2)^-1 is a
 * non-square mod p (p = 5 mod 8), a non-zero twist point has trivial 2-torsion
 * component iff x' != 0 and N_{Fp4/Fp}(x')^((p-1)/2) = 1.
 *
 * Final exponentiation
 * --------------------
 * (p^16 - 1)/r = (p^8 - 1) * h, easy part g = fro8(f) * f^-1 in G_{Phi_16}(p),
 * hard part h = sum_{i=0..7} h_i p^i evaluated via two 4-stream Frobenius
 * Shamir tables and 339 cyclotomic squarings (fp16_sqr_cyc, 36 fp_mul each).
 */
#include "elips/kss16_pairing.h"
#include "elips/random.h"
#include <string.h>

void ep16_dbl(ep16_t *r, const ep16_t *p);

/* --- group law on E(Fp16): y^2 = x^3 + x --------------------------------- */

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
    if (ep16_is_infinity(p)) {
        fp16_set_zero(x);
        fp16_set_zero(y);
        return 0;
    }
    if (fp16_is_one(p->z)) {
        fp16_copy(x, p->x);
        fp16_copy(y, p->y);
        return 1;
    }
    fp16_t zi;
    fp16_inv(zi, p->z);
    fp16_mul(x, p->x, zi);
    fp16_mul(y, p->y, zi);
    return 1;
}

static void ep16_a(fp16_t out)
{
    fp16_set_zero(out);
    fp_set_one(out[0]);
}

void ep16_add(ep16_t *r, const ep16_t *p, const ep16_t *q)
{
    if (ep16_is_infinity(p)) { ep16_copy(r, q); return; }
    if (ep16_is_infinity(q)) { ep16_copy(r, p); return; }

    fp16_t px, py, qx, qy, dx, dy, lam, x3, y3, t;
    ep16_to_affine(px, py, p);
    ep16_to_affine(qx, qy, q);
    fp16_sub(dx, qx, px);
    fp16_sub(dy, qy, py);

    if (fp16_is_zero(dx)) {
        if (fp16_is_zero(dy)) ep16_dbl(r, p);
        else                  ep16_set_infinity(r);
        return;
    }

    fp16_inv(t, dx);
    fp16_mul(lam, dy, t);
    fp16_sqr(x3, lam);
    fp16_sub(x3, x3, px);
    fp16_sub(x3, x3, qx);
    fp16_sub(y3, px, x3);
    fp16_mul(y3, lam, y3);
    fp16_sub(y3, y3, py);

    fp16_copy(r->x, x3);
    fp16_copy(r->y, y3);
    fp16_set_one(r->z);
}

void ep16_dbl(ep16_t *r, const ep16_t *p)
{
    fp16_t px, py;
    if (!ep16_to_affine(px, py, p) || fp16_is_zero(py)) {
        ep16_set_infinity(r);
        return;
    }

    fp16_t num, den, lam, x3, y3, x2, t;
    fp16_sqr(x2, px);
    fp16_add(num, x2, x2);
    fp16_add(num, num, x2);
    ep16_a(t);
    fp16_add(num, num, t);
    fp16_add(den, py, py);
    fp16_inv(t, den);
    fp16_mul(lam, num, t);
    fp16_sqr(x3, lam);
    fp16_sub(x3, x3, px);
    fp16_sub(x3, x3, px);
    fp16_sub(y3, px, x3);
    fp16_mul(y3, lam, y3);
    fp16_sub(y3, y3, py);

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
    fp16_t x, y, lhs, rhs, t;
    if (!ep16_to_affine(x, y, p)) return 1;
    fp16_sqr(lhs, y);
    fp16_sqr(t, x);
    fp16_mul(rhs, t, x);
    fp16_add(rhs, rhs, x);
    return fp16_eq(lhs, rhs);
}

int ep16_eq(const ep16_t *a, const ep16_t *b)
{
    int az = ep16_is_infinity(a), bz = ep16_is_infinity(b);
    if (az || bz) return az && bz;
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

/* --- Quartic twist E'(Fp4): Y^2 Z = X^3 + v^-1 X Z^2 --------------------- */

typedef struct { fp16_f4_t x, y, z; } ep4_t;

static void ep4_set_infinity(ep4_t *r)
{
    fp16_f4_set_zero(r->x);
    fp16_f4_set_one(r->y);
    fp16_f4_set_zero(r->z);
}

static int ep4_is_infinity(const ep4_t *p)
{
    return fp16_f4_is_zero(p->z);
}

static void ep4_from_affine(ep4_t *r, const fp16_f4_t x, const fp16_f4_t y)
{
    fp16_f4_copy(r->x, x);
    fp16_f4_copy(r->y, y);
    fp16_f4_set_one(r->z);
}

static int ep4_eq(const ep4_t *a, const ep4_t *b)
{
    int az = ep4_is_infinity(a), bz = ep4_is_infinity(b);
    if (az || bz) return az && bz;
    fp16_f4_t t0, t1;
    fp16_f4_mul(t0, a->x, b->z);
    fp16_f4_mul(t1, b->x, a->z);
    if (!fp16_f4_eq(t0, t1)) return 0;
    fp16_f4_mul(t0, a->y, b->z);
    fp16_f4_mul(t1, b->y, a->z);
    return fp16_f4_eq(t0, t1);
}

/* Extract (qx4, qy4) in Fp4^2 iff (qx16, qy16) = (qx4 * w^2, qy4 * w^3). */
static int extract_twist_affine(fp16_f4_t qx4, fp16_f4_t qy4,
                                const fp16_t qx16, const fp16_t qy16)
{
    for (int i = 0; i < 16; i++) {
        if ((i & 3) == 2) fp_copy(qx4[i >> 2], qx16[i]);
        else if (!fp_is_zero(qx16[i])) return 0;

        if ((i & 3) == 3) fp_copy(qy4[i >> 2], qy16[i]);
        else if (!fp_is_zero(qy16[i])) return 0;
    }
    return 1;
}

static int ep4_on_curve_affine(const fp16_f4_t x, const fp16_f4_t y)
{
    fp16_f4_t lhs, x2, rhs, ax;
    fp16_f4_sqr(lhs, y);
    fp16_f4_sqr(x2, x);
    fp16_f4_mul(rhs, x2, x);
    fp16_f4_mul_vinv(ax, x);
    fp16_f4_add(rhs, rhs, ax);
    return fp16_f4_eq(lhs, rhs);
}

/* Skew-Frobenius pi_tilde = psi^-1 o pi_p o psi on affine E'(Fp4):
 *   fx[i] = x[i] * TWIST_FRO_C[i],  rx = fx * GAMMA_X_C * v^2
 *   fy[i] = y[i] * TWIST_FRO_C[i],  ry = fy * GAMMA_Y_C * v. */
static void ep4_skew_frobenius_affine(fp16_f4_t rx, fp16_f4_t ry,
                                      const fp16_f4_t qx, const fp16_f4_t qy)
{
    fp16_f4_t fx, fy;
    fp_copy(fx[0], qx[0]);
    fp_copy(fy[0], qy[0]);
    for (int i = 1; i < 4; i++) {
        fp_mul(fx[i], qx[i], ELIPS_TWIST_FRO_C[i]);
        fp_mul(fy[i], qy[i], ELIPS_TWIST_FRO_C[i]);
    }
    /* fx * v^2 = 2 fx[2] + 2 fx[3] v + fx[0] v^2 + fx[1] v^3 */
    fp_t t;
    fp_add(t, fx[2], fx[2]); fp_mul(rx[0], t, ELIPS_TWIST_GAMMA_X_C);
    fp_add(t, fx[3], fx[3]); fp_mul(rx[1], t, ELIPS_TWIST_GAMMA_X_C);
    fp_mul(rx[2], fx[0], ELIPS_TWIST_GAMMA_X_C);
    fp_mul(rx[3], fx[1], ELIPS_TWIST_GAMMA_X_C);

    /* fy * v = 2 fy[3] + fy[0] v + fy[1] v^2 + fy[2] v^3 */
    fp_add(t, fy[3], fy[3]); fp_mul(ry[0], t, ELIPS_TWIST_GAMMA_Y_C);
    fp_mul(ry[1], fy[0], ELIPS_TWIST_GAMMA_Y_C);
    fp_mul(ry[2], fy[1], ELIPS_TWIST_GAMMA_Y_C);
    fp_mul(ry[3], fy[2], ELIPS_TWIST_GAMMA_Y_C);
}

/* Homogeneous projective doubling T <- 2T on Y^2 Z = X^3 + v^-1 X Z^2, with
 * optional sparse tangent line L = l0 + l1*w + l3*w^3 evaluated at (px, py). */
static void ep4_dbl_line(ep4_t *T,
                         fp16_f4_t l0, fp16_f4_t l1, fp16_f4_t l3,
                         const fp_t px, const fp_t py, int want_line)
{
    if (ep4_is_infinity(T) || fp16_f4_is_zero(T->y)) {
        if (want_line) {
            fp16_f4_set_one(l0);
            fp16_f4_set_zero(l1);
            fp16_f4_set_zero(l3);
        }
        ep4_set_infinity(T);
        return;
    }

    fp16_f4_t XX, YY, ZZ, W, aZZ, S, YS, B, WW, fourB, eightB, H;
    fp16_f4_t X3, Y3, Z3, t0, t1;

    fp16_f4_sqr(XX, T->x);
    fp16_f4_sqr(YY, T->y);
    fp16_f4_sqr(ZZ, T->z);

    fp16_f4_add(W, XX, XX);
    fp16_f4_add(W, W, XX);
    fp16_f4_mul_vinv(aZZ, ZZ);
    fp16_f4_add(W, W, aZZ);                     /* W = 3 X^2 + v^-1 Z^2 */

    fp16_f4_mul(S, T->y, T->z);                 /* S = Y Z              */
    fp16_f4_mul(YS, YY, T->z);                  /* YS = Y^2 Z           */
    fp16_f4_mul(B, T->x, YS);                   /* B = X Y^2 Z          */

    fp16_f4_sqr(WW, W);
    fp16_f4_add(fourB, B, B);
    fp16_f4_add(fourB, fourB, fourB);
    fp16_f4_add(eightB, fourB, fourB);
    fp16_f4_sub(H, WW, eightB);                 /* H = W^2 - 8 B        */

    if (want_line) {
        fp16_f4_mul(t0, S, T->z);
        fp16_f4_add(t0, t0, t0);                /* 2 Y Z^2              */
        fp16_f4_mul_fp(l0, t0, py);

        fp16_f4_mul(t0, W, T->z);
        fp16_f4_mul_fp(l1, t0, px);
        fp16_f4_neg(l1, l1);                    /* -W Z xP              */

        fp16_f4_mul(t0, W, T->x);
        fp16_f4_add(t1, YS, YS);
        fp16_f4_sub(l3, t0, t1);                /* W X - 2 Y^2 Z        */
    }

    fp16_f4_mul(X3, H, S);
    fp16_f4_add(X3, X3, X3);                    /* X3 = 2 H S           */

    fp16_f4_sub(t0, fourB, H);
    fp16_f4_mul(t0, W, t0);
    fp16_f4_sqr(t1, YS);
    fp16_f4_add(t1, t1, t1);
    fp16_f4_add(t1, t1, t1);
    fp16_f4_add(t1, t1, t1);
    fp16_f4_sub(Y3, t0, t1);                    /* W(4B - H) - 8(Y^2 Z)^2 */

    fp16_f4_sqr(t0, S);
    fp16_f4_mul(Z3, S, t0);
    fp16_f4_add(Z3, Z3, Z3);
    fp16_f4_add(Z3, Z3, Z3);
    fp16_f4_add(Z3, Z3, Z3);                    /* Z3 = 8 S^3           */

    fp16_f4_copy(T->x, X3);
    fp16_f4_copy(T->y, Y3);
    fp16_f4_copy(T->z, Z3);
}

/* Mixed addition T <- T + (qx : qy : 1) on E'(Fp4), with optional sparse line. */
static void ep4_add_line_mixed(ep4_t *T,
                               fp16_f4_t l0, fp16_f4_t l1, fp16_f4_t l3,
                               const fp16_f4_t qx, const fp16_f4_t qy,
                               const fp_t px, const fp_t py, int want_line)
{
    if (ep4_is_infinity(T)) {
        if (want_line) {
            fp16_f4_set_one(l0);
            fp16_f4_set_zero(l1);
            fp16_f4_set_zero(l3);
        }
        ep4_from_affine(T, qx, qy);
        return;
    }

    fp16_f4_t U, V, VV, VVV, VVX, UU, UUZ, A, X3, Y3, Z3, t0, t1;
    fp16_f4_mul(U, qy, T->z);
    fp16_f4_sub(U, U, T->y);                    /* U = qy Z - Y         */
    fp16_f4_mul(V, qx, T->z);
    fp16_f4_sub(V, V, T->x);                    /* V = qx Z - X         */

    if (fp16_f4_is_zero(V)) {
        if (fp16_f4_is_zero(U)) {
            ep4_dbl_line(T, l0, l1, l3, px, py, want_line);
        } else {
            if (want_line) {
                /* Vertical line xP - qx w^2 lies in Fp8* and dies in p^8 - 1. */
                fp16_f4_set_one(l0);
                fp16_f4_set_zero(l1);
                fp16_f4_set_zero(l3);
            }
            ep4_set_infinity(T);
        }
        return;
    }

    if (want_line) {
        fp16_f4_mul_fp(l0, V, py);              /* V yP                 */
        fp16_f4_mul_fp(l1, U, px);
        fp16_f4_neg(l1, l1);                    /* -U xP                */
        fp16_f4_mul(t0, U, qx);
        fp16_f4_mul(t1, V, qy);
        fp16_f4_sub(l3, t0, t1);                /* U qx - V qy          */
    }

    fp16_f4_sqr(VV, V);
    fp16_f4_mul(VVV, V, VV);
    fp16_f4_mul(VVX, VV, T->x);
    fp16_f4_sqr(UU, U);
    fp16_f4_mul(UUZ, UU, T->z);

    fp16_f4_add(t0, VVX, VVX);
    fp16_f4_sub(A, UUZ, VVV);
    fp16_f4_sub(A, A, t0);                      /* A = U^2 Z - V^3 - 2 V^2 X */

    fp16_f4_mul(X3, V, A);
    fp16_f4_sub(t0, VVX, A);
    fp16_f4_mul(t0, U, t0);
    fp16_f4_mul(t1, VVV, T->y);
    fp16_f4_sub(Y3, t0, t1);                    /* U(V^2 X - A) - V^3 Y */
    fp16_f4_mul(Z3, VVV, T->z);

    fp16_f4_copy(T->x, X3);
    fp16_f4_copy(T->y, Y3);
    fp16_f4_copy(T->z, Z3);
}

/* Signed-NAF projective Miller loop on E'(Fp4).  Returns running point T_out. */
static void miller_ep4_naf(fp16_t f, ep4_t *T_out,
                           const fp16_f4_t qx, const fp16_f4_t qy,
                           const fp_t px, const fp_t py,
                           const signed char *loop, int top, int want_f)
{
    fp16_f4_t nqy, l0, l1, l3;
    fp16_f4_neg(nqy, qy);

    ep4_t T;
    if (loop[top] > 0) ep4_from_affine(&T, qx, qy);
    else               ep4_from_affine(&T, qx, nqy);

    if (want_f) fp16_set_one(f);

    for (int i = top - 1; i >= 0; i--) {
        if (want_f) fp16_sqr(f, f);
        ep4_dbl_line(&T, l0, l1, l3, px, py, want_f);
        if (want_f) fp16_mul_sparse_013(f, f, l0, l1, l3);

        if (loop[i] != 0) {
            const fp_t *ay = (loop[i] > 0) ? qy : nqy;
            ep4_add_line_mixed(&T, l0, l1, l3, qx, ay, px, py, want_f);
            if (want_f) fp16_mul_sparse_013(f, f, l0, l1, l3);
        }
    }
    if (T_out) *T_out = T;
}

/* --- Affine fallback Miller loop (kept for kss16_tate_pairing & off-twist) - */

static void miller_step_dbl_aff(fp16_t f, fp16_t Rx, fp16_t Ry,
                                const fp16_t px, const fp16_t py,
                                fp16_t nx, fp16_t ny)
{
    fp16_t x2, num, den, lam, a16;
    fp16_sqr(x2, Rx);
    fp16_add(num, x2, x2);
    fp16_add(num, num, x2);
    ep16_a(a16);
    fp16_add(num, num, a16);
    fp16_add(den, Ry, Ry);
    fp16_inv(lam, den);
    fp16_mul(lam, lam, num);

    fp16_sqr(nx, lam);
    fp16_sub(nx, nx, Rx);
    fp16_sub(nx, nx, Rx);
    fp16_sub(ny, Rx, nx);
    fp16_mul(ny, ny, lam);
    fp16_sub(ny, ny, Ry);

    fp16_t l, v, t;
    fp16_sub(l, py, Ry);
    fp16_sub(t, px, Rx);
    fp16_mul(t, t, lam);
    fp16_sub(l, l, t);
    fp16_sub(v, px, nx);

    fp16_sqr(f, f);
    fp16_mul(f, f, l);
    fp16_inv(t, v);
    fp16_mul(f, f, t);

    fp16_copy(Rx, nx);
    fp16_copy(Ry, ny);
}

static int miller_step_add_aff(fp16_t f, fp16_t Rx, fp16_t Ry,
                               const fp16_t qx, const fp16_t qy,
                               const fp16_t px, const fp16_t py,
                               fp16_t nx, fp16_t ny)
{
    fp16_t dx, dy, lam, l, v, t;
    fp16_sub(dx, qx, Rx);
    fp16_sub(dy, qy, Ry);

    if (fp16_is_zero(dx)) {
        if (fp16_is_zero(dy)) {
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
                return 1;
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
        fp16_sub(l, px, qx);
        fp16_mul(f, f, l);
        return 1;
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

static void miller_generic_aff(fp16_t f, const fp16_t qx, const fp16_t qy,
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
        if (r_inf) fp16_sqr(f, f);
        else       miller_step_dbl_aff(f, Rx, Ry, px, py, nx, ny);
        if ((m[i >> 6] >> (i & 63)) & 1) {
            if (r_inf) {
                fp16_copy(Rx, qx);
                fp16_copy(Ry, qy);
                r_inf = 0;
            } else {
                r_inf = miller_step_add_aff(f, Rx, Ry, qx, qy, px, py, nx, ny);
            }
        }
    }
}

void kss16_miller(fp16_t f, const fp16_t qx, const fp16_t qy,
                  const fp_t px, const fp_t py)
{
    fp16_f4_t qx4, qy4;
    if (extract_twist_affine(qx4, qy4, qx, qy)) {
        miller_ep4_naf(f, NULL, qx4, qy4, px, py, ELIPS_LOOP, ELIPS_LOOP_TOP, 1);
        return;
    }
    fp16_t px16, py16;
    fp16_set_zero(px16);
    fp16_set_zero(py16);
    fp_copy(px16[0], px);
    fp_copy(py16[0], py);
    limb_t m[(ELIPS_TRACE_BITS + 63) / 64];
    for (int i = 0; i < (ELIPS_TRACE_BITS + 63) / 64; i++)
        m[i] = ELIPS_TRACE[i];
    limb_t borrow = 1;
    for (int i = 0; i < (ELIPS_TRACE_BITS + 63) / 64 && borrow; i++) {
        limb_t t = m[i] - borrow;
        borrow = (m[i] < borrow) ? 1 : 0;
        m[i] = t;
    }
    miller_generic_aff(f, qx, qy, px16, py16, m, ELIPS_TRACE_BITS);
}

static void opt_ate_miller_ep4(fp16_t f, int *sub_ok,
                               const fp16_f4_t qx4, const fp16_f4_t qy4,
                               const fp_t px, const fp_t py)
{
    ep4_t Tx, T_2q5;
    fp16_f4_t q1x, q1y, q5x, q5y, l0, l1, l3;

    miller_ep4_naf(f, &Tx, qx4, qy4, px, py, ELIPS_X_LOOP, ELIPS_X_LOOP_TOP, 1);

    /* Chord l_{[x]Q', pi~(Q')}(P) */
    ep4_skew_frobenius_affine(q1x, q1y, qx4, qy4);
    ep4_add_line_mixed(&Tx, l0, l1, l3, q1x, q1y, px, py, 1);
    fp16_mul_sparse_013(f, f, l0, l1, l3);

    /* Conjugated tangent fro8(l_{pi~^5(Q'), pi~^5(Q')}(P)):
     * fro8(L0 + L1*w + L3*w^3) = L0 + (-L1)*w + (-L3)*w^3. */
    fp16_f4_copy(q5x, q1x);
    fp16_f4_copy(q5y, q1y);
    for (int j = 0; j < 4; j++)
        ep4_skew_frobenius_affine(q5x, q5y, q5x, q5y);

    ep4_from_affine(&T_2q5, q5x, q5y);
    ep4_dbl_line(&T_2q5, l0, l1, l3, px, py, 1);
    fp16_f4_neg(l1, l1);
    fp16_f4_neg(l3, l3);
    fp16_mul_sparse_013(f, f, l0, l1, l3);

    if (sub_ok) *sub_ok = ep4_eq(&Tx, &T_2q5);
}

void kss16_opt_ate_miller(fp16_t f, const fp16_t qx, const fp16_t qy,
                          const fp_t px, const fp_t py)
{
    fp16_f4_t qx4, qy4;
    if (!extract_twist_affine(qx4, qy4, qx, qy)) {
        fp16_set_one(f);
        return;
    }
    opt_ate_miller_ep4(f, NULL, qx4, qy4, px, py);
}

/* --- Final exponentiation -------------------------------------------------- */

static void build_shamir4_table(fp16_t tab[16], const fp16_t base[4])
{
    fp16_set_one(tab[0]);
    for (int b = 0; b < 4; b++) {
        int step = 1 << b;
        fp16_copy(tab[step], base[b]);
        for (int m = 1; m < step; m++)
            fp16_mul(tab[step | m], tab[m], base[b]);
    }
}

void kss16_final_exp(fp16_t r, const fp16_t f)
{
    if (fp16_is_zero(f)) {
        fp16_set_zero(r);
        return;
    }
    /* Easy part: g = f^(p^8 - 1) = fro8(f) * f^-1 in G_{Phi_16}(p). */
    fp16_t g[8], fi;
    fp16_frobenius8(g[0], f);
    fp16_inv(fi, f);
    fp16_mul(g[0], g[0], fi);

    /* Hard part: g^((p^8 + 1)/r) = prod_{i=0..7} (fro^i(g))^h_i. */
    for (int i = 1; i < 8; i++)
        fp16_frobenius(g[i], g[i - 1]);

    fp16_t tabA[16], tabB[16], acc;
    /* Pass both halves relative to g: GCC sizes &g[i] as just one fp16_t. */
    build_shamir4_table(tabA, g);
    build_shamir4_table(tabB, g + 4);

    fp16_set_one(acc);
    int started = 0;
    for (int bit = ELIPS_HARD_BASE_P_BITS - 1; bit >= 0; bit--) {
        int limb = bit >> 6, sh = bit & 63;
        int mA = (int)(((ELIPS_HARD_BASE_P[0][limb] >> sh) & 1)
                     | (((ELIPS_HARD_BASE_P[1][limb] >> sh) & 1) << 1)
                     | (((ELIPS_HARD_BASE_P[2][limb] >> sh) & 1) << 2)
                     | (((ELIPS_HARD_BASE_P[3][limb] >> sh) & 1) << 3));
        int mB = (int)(((ELIPS_HARD_BASE_P[4][limb] >> sh) & 1)
                     | (((ELIPS_HARD_BASE_P[5][limb] >> sh) & 1) << 1)
                     | (((ELIPS_HARD_BASE_P[6][limb] >> sh) & 1) << 2)
                     | (((ELIPS_HARD_BASE_P[7][limb] >> sh) & 1) << 3));

        if (started) fp16_sqr_cyc(acc, acc);
        if (mA) {
            if (!started) { fp16_copy(acc, tabA[mA]); started = 1; }
            else            fp16_mul(acc, acc, tabA[mA]);
        }
        if (mB) {
            if (!started) { fp16_copy(acc, tabB[mB]); started = 1; }
            else            fp16_mul(acc, acc, tabB[mB]);
        }
    }
    fp16_copy(r, acc);
}

/* --- Generators & fast subgroup membership --------------------------------- */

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

/* Verify 2-descent quadratic character on E'(Fp4): x' != 0 and
 * N_{Fp4/Fp}(x')^((p-1)/2) == 1 (rejects T2 = (0,0) and T2 + G2 of order 2r). */
static int ep4_passes_2descent(const fp16_f4_t qx4)
{
    if (fp16_f4_is_zero(qx4)) return 0;
    fp_t norm_fp, leg;
    fp16_f4_norm_fp(norm_fp, qx4);
    fp_exp(leg, norm_fp, ELIPS_PM1_HALF, ELIPS_PM1_HALF_BITS);
    return fp_eq(leg, FP_ONE);
}

static int g2_extract_and_validate_ep4(fp16_f4_t qx4, fp16_f4_t qy4,
                                       const ep16_t *Q, int check_endo)
{
    if (ep16_is_infinity(Q)) return 0;
    fp16_t qx16, qy16;
    if (!ep16_to_affine(qx16, qy16, Q)) return 0;
    if (!extract_twist_affine(qx4, qy4, qx16, qy16)) return 0;
    if (!ep4_on_curve_affine(qx4, qy4)) return 0;
    if (!ep4_passes_2descent(qx4)) return 0;
    if (!check_endo) return 1;

    fp_t dummy = {0};
    fp16_t unused_f;
    ep4_t Tx, T_2q5;
    fp16_f4_t q1x, q1y, q5x, q5y, l0, l1, l3;

    miller_ep4_naf(unused_f, &Tx, qx4, qy4, dummy, dummy,
                   ELIPS_X_LOOP, ELIPS_X_LOOP_TOP, 0);
    ep4_skew_frobenius_affine(q1x, q1y, qx4, qy4);
    ep4_add_line_mixed(&Tx, l0, l1, l3, q1x, q1y, dummy, dummy, 0);

    fp16_f4_copy(q5x, q1x);
    fp16_f4_copy(q5y, q1y);
    for (int j = 0; j < 4; j++)
        ep4_skew_frobenius_affine(q5x, q5y, q5x, q5y);
    ep4_from_affine(&T_2q5, q5x, q5y);
    ep4_dbl_line(&T_2q5, l0, l1, l3, dummy, dummy, 0);

    return ep4_eq(&Tx, &T_2q5);
}

int kss16_g2_in_subgroup(const ep16_t *Q)
{
    fp16_f4_t qx4, qy4;
    return g2_extract_and_validate_ep4(qx4, qy4, Q, 1);
}

static int validate_g1(fp_t px, fp_t py, const ep_t *P)
{
    if (ep_is_infinity(P) || !ep_on_curve(P)) return 0;
    ep_t rP;
    ep_mul(&rP, P, ELIPS_ORDER, ELIPS_ORDER_BITS);
    if (!ep_is_infinity(&rP)) return 0;
    return ep_to_affine(px, py, P);
}

int kss16_pairing(fp16_t out, const ep_t *P, const ep16_t *Q)
{
    fp_t px, py;
    fp16_f4_t qx4, qy4;
    if (!validate_g1(px, py, P) ||
        !g2_extract_and_validate_ep4(qx4, qy4, Q, 1)) {
        fp16_set_one(out);
        return 0;
    }

    fp16_t f;
    miller_ep4_naf(f, NULL, qx4, qy4, px, py, ELIPS_LOOP, ELIPS_LOOP_TOP, 1);
    kss16_final_exp(out, f);
    return 1;
}

int kss16_opt_ate_pairing(fp16_t out, const ep_t *P, const ep16_t *Q)
{
    fp_t px, py;
    fp16_f4_t qx4, qy4;
    if (!validate_g1(px, py, P) ||
        !g2_extract_and_validate_ep4(qx4, qy4, Q, 0)) {
        fp16_set_one(out);
        return 0;
    }

    fp16_t f;
    int sub_ok = 0;
    opt_ate_miller_ep4(f, &sub_ok, qx4, qy4, px, py);
    if (!sub_ok) {
        fp16_set_one(out);
        return 0;
    }
    kss16_final_exp(out, f);
    return 1;
}

int kss16_tate_pairing(fp16_t out, const ep_t *P, const ep16_t *Q)
{
    fp_t ppa, ppb;
    if (!validate_g1(ppa, ppb, P) || !kss16_g2_in_subgroup(Q)) {
        fp16_set_one(out);
        return 0;
    }

    fp16_t qx, qy, px16, py16, f;
    if (!ep16_to_affine(qx, qy, Q)) {
        fp16_set_one(out);
        return 0;
    }
    fp16_set_zero(px16);
    fp16_set_zero(py16);
    fp_copy(px16[0], ppa);
    fp_copy(py16[0], ppb);

    miller_generic_aff(f, px16, py16, qx, qy, ELIPS_ORDER, ELIPS_ORDER_BITS);
    kss16_final_exp(out, f);
    return 1;
}
