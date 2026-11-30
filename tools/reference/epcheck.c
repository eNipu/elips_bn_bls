#include "elips/ec.h"
#include <stdio.h>
#include <string.h>

static int wbits(const limb_t *a, int n) {
    int b = n * 64;
    while (b > 0 && !((a[(b - 1) >> 6] >> ((b - 1) & 63)) & 1)) b--;
    return b;
}

int main(void) {
    limb_t xv = 170253;
    fp_t xa, rhs;
    fp_set_zero(xa); xa[0] = xv; fp_mul(xa, xa, FP_R2);   /* x in Montgomery */
    fp_sqr(rhs, xa); fp_mul(rhs, rhs, xa); fp_add(rhs, rhs, xa); /* x^3 + x */

    limb_t p[FP_LIMBS]; memcpy(p, FP_MODULUS, sizeof p);
    /* pn = (p+3) >> 3 */
    limb_t pn[FP_LIMBS]; memcpy(pn, p, sizeof pn);
    unsigned __int128 c = 3;
    for (int i = 0; i < FP_LIMBS; i++) {
        unsigned __int128 s = (unsigned __int128)pn[i] + (c & 0xffffffffffffffffULL);
        pn[i] = (limb_t)s; c = s >> 64;
    }
    for (int i = 0; i < FP_LIMBS; i++) {
        limb_t hi = (i + 1 < FP_LIMBS) ? pn[i + 1] : 0;
        pn[i] = (pn[i] >> 3) | (hi << 61);
    }
    int eb = wbits(pn, FP_LIMBS);
    fp_t yv; fp_exp(yv, rhs, pn, eb);
    fp_t chk; fp_sqr(chk, yv);
    if (!fp_eq(chk, rhs)) {
        /* y *= 2^((p-1)/4) */
        limb_t pm1[FP_LIMBS]; memcpy(pm1, p, sizeof pm1);
        limb_t borrow = 1;
        for (int i = 0; i < FP_LIMBS && borrow; i++) {
            limb_t t = pm1[i] - borrow; borrow = (pm1[i] < borrow) ? 1 : 0; pm1[i] = t;
        }
        for (int i = 0; i < FP_LIMBS; i++) {
            limb_t hi = (i + 1 < FP_LIMBS) ? pm1[i + 1] : 0;
            pm1[i] = (pm1[i] >> 2) | (hi << 62);
        }
        int wb = wbits(pm1, FP_LIMBS);
        fp_t two; fp_set_zero(two); two[0] = 2; fp_mul(two, two, FP_R2);
        fp_t w; fp_exp(w, two, pm1, wb);
        fp_mul(yv, yv, w);
        fp_sqr(chk, yv);
        printf("after adjust y^2==a: %d\n", fp_eq(chk, rhs));
    } else printf("y^2==a direct: 1\n");

    ep_t P; ep_from_affine(&P, xa, yv);
    printf("ep_on_curve(P): %d\n", ep_on_curve(&P));

    /* what b does ep_curve_b produce? compare against b=1 and b=4 in Montgomery */
    fp_t b; ep_curve_b(b);
    fp_t one, four; fp_set_one(one);
    fp_set_zero(four); four[0] = 4; fp_mul(four, four, FP_R2);
    printf("curve_b == 1: %d, == 4: %d\n", fp_eq(b, one), fp_eq(b, four));

    ep_t rP; ep_mul(&rP, &P, ELIPS_ORDER, ELIPS_ORDER_BITS);
    printf("[r]P infinity (ep_mul): %d\n", ep_is_infinity(&rP));
    return 0;
}
