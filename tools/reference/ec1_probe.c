/* Probe: reproduce the gen tool's find_g1 cross-check failure in isolation.
 * For small x, compute P on y^2 = x^3 + 4x via fp_sqrt5, then compare
 * affine ec1_mul([r]) with the library ep_mul([r]).  Prints both results
 * and the point coordinates so the mismatch can be inspected. */
#define ELIPS_CURVE_KSS16 1
#include <stdio.h>
#include <string.h>
#include "elips/fp.h"
#include "elips/ec.h"
#include "elips/kss16_pairing.h"

static void fp_mont_small(fp_t r, limb_t v)
{
    fp_set_zero(r);
    r[0] = v;
    fp_mul(r, r, FP_R2);
}

static int fp_sqrt5(fp_t r, const fp_t a)
{
    limb_t e[FP_LIMBS], pm[FP_LIMBS];
    memcpy(pm, FP_MODULUS, sizeof pm);
    limb_t carry = 3;
    for (int i = 0; i < FP_LIMBS; i++) {
        limb_t t = pm[i] + carry;
        carry = (t < pm[i]) ? 1 : 0;
        pm[i] = t;
    }
    for (int i = 0; i < FP_LIMBS; i++) {
        limb_t lo = (i + 1 < FP_LIMBS) ? pm[i + 1] : 0;
        e[i] = (pm[i] >> 3) | (lo << 61);
    }
    fp_t r1, r2, neg_a;
    fp_exp(r1, a, e, FP_BITS);
    fp_sqr(r2, r1);
    fp_neg(neg_a, a);
    if (fp_eq(r2, a)) { fp_copy(r, r1); return 1; }
    if (!fp_eq(r2, neg_a)) return 0;
    memcpy(pm, FP_MODULUS, sizeof pm);
    pm[0] -= 1;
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

static fp_t EC1_A;

typedef struct { fp_t x, y; int inf; } pt1_t;

static void ec1_add(pt1_t *r, const pt1_t *p, const pt1_t *q)
{
    if (p->inf) { *r = *q; return; }
    if (q->inf) { *r = *p; return; }
    fp_t lam, xr, yr, dx, dy, x20, num, den, din;
    if (fp_eq(p->x, q->x)) {
        fp_add(dy, p->y, q->y);
        if (fp_is_zero(dy)) { r->inf = 1; return; }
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

int main(void)
{
    fp_set_zero(EC1_A); EC1_A[0] = 4; fp_mul(EC1_A, EC1_A, FP_R2);

    for (limb_t x = 1; x < 40; x++) {
        fp_t xa, rhs, y;
        fp_mont_small(xa, x);
        fp_sqr(rhs, xa);
        fp_mul(rhs, rhs, xa);
        fp_t ax; fp_mul(ax, xa, EC1_A);
        fp_add(rhs, rhs, ax);
        if (!fp_sqrt5(y, rhs)) continue;
        pt1_t P = { {0}, {0}, 0 };
        fp_copy(P.x, xa); fp_copy(P.y, y);

        pt1_t rG; ec1_mul(&rG, &P, ELIPS_ORDER, ELIPS_ORDER_BITS);
        ep_t Pe, rPe;
        ep_from_affine(&Pe, P.x, P.y);
        ep_mul(&rPe, &Pe, ELIPS_ORDER, ELIPS_ORDER_BITS);
        int affine_inf = rG.inf, lib_inf = ep_is_infinity(&rPe);
        printf("x=%2llu: affine[r] inf=%d  lib[r] inf=%d  on_curve=%d %s\n",
               (unsigned long long)x, affine_inf, lib_inf, ep_on_curve(&Pe),
               (affine_inf == lib_inf) ? "ok" : "MISMATCH");
        if (affine_inf != lib_inf) {
            /* compare a small scalar to see whether the group laws differ at all */
            pt1_t a5; limb_t five[FP_LIMBS] = {5,0,0,0,0,0};
            ec1_mul(&a5, &P, five, 3);
            ep_t m5; ep_mul(&m5, &Pe, five, 3);
            ep_t a5e; ep_from_affine(&a5e, a5.x, a5.y);
            printf("   [5] affine==lib: %d (affine inf=%d)\n", ep_eq(&a5e, &m5), a5.inf);
        }
    }
    return 0;
}
