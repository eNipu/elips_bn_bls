/* Probe: does ep_mul agree with a naive double-and-add ladder on E(Fp)
 * for KSS16 (y^2 = x^3 + 4x)?  The gen tool reports a mismatch, so check
 * ep_add/ep_dbl/ep_mul directly. */
#include <stdio.h>
#include <string.h>
#include "elips/fp.h"
#include "elips/ec.h"
#include "elips/kss16_pairing.h"

int main(void)
{
    fp_t a4; fp_set_zero(a4); a4[0] = 4; fp_mul(a4, a4, FP_R2); /* a=4 Montgomery */

    /* (p+3)/8 as plain limbs for the p%8==5 square root attempt */
    limb_t P[FP_LIMBS], e[FP_LIMBS];
    for (int i = 0; i < FP_LIMBS; i++) P[i] = FP_MODULUS[i];
    limb_t c = 3;
    for (int i = 0; i < FP_LIMBS; i++) { limb_t s = P[i] + c; P[i] = s; c = (s < c); }
    for (int i = 0; i < FP_LIMBS; i++) { e[i] = P[i] >> 3; if (i + 1 < FP_LIMBS) e[i] |= P[i+1] << 61; }

    for (unsigned long long xi = 1; xi < 200000; xi++) {
        fp_t x, rhs, s, s2, y;
        fp_set_zero(x); x[0] = (limb_t)xi; fp_mul(x, x, FP_R2); /* plain xi -> Montgomery */
        fp_sqr(rhs, x); fp_mul(rhs, rhs, x);
        fp_t ax; fp_mul(ax, x, a4); fp_add(rhs, rhs, ax); /* x^3 + 4x */
        fp_exp(s, rhs, e, 336);
        fp_sqr(s2, s);
        if (!fp_eq(s2, rhs)) continue;
        fp_copy(y, s);
        ep_t P; ep_from_affine(&P, x, y);
        printf("x=%llu ep_on_curve=%d\n", xi, ep_on_curve(&P));

        /* naive ladder with ep_dbl/ep_add */
        ep_t acc, t; ep_set_infinity(&acc);
        for (int i = ELIPS_ORDER_BITS - 1; i >= 0; i--) {
            ep_dbl(&t, &acc); acc = t;
            if ((ELIPS_ORDER[i/64] >> (i%64)) & 1) { ep_add(&t, &acc, &P); acc = t; }
        }
        ep_t m1; ep_mul(&m1, &P, ELIPS_ORDER, ELIPS_ORDER_BITS);
        printf("naive [r]P inf=%d ; ep_mul [r]P inf=%d ; equal=%d\n",
               ep_is_infinity(&acc), ep_is_infinity(&m1), ep_eq(&acc, &m1));

        /* small scalar: [5]P naive vs ep_mul */
        limb_t five[FP_LIMBS] = {5,0,0,0,0,0};
        ep_t a5, m5; ep_set_infinity(&a5);
        for (int i = 2; i >= 0; i--) {
            ep_dbl(&t, &a5); a5 = t;
            if ((5 >> i) & 1) { ep_add(&t, &a5, &P); a5 = t; }
        }
        ep_mul(&m5, &P, five, 3);
        printf("[5]P naive==ep_mul: %d (inf=%d)\n", ep_eq(&a5, &m5), ep_is_infinity(&a5));

        /* [2]P: ep_dbl vs ep_add(P,P) */
        ep_t d, s2p; ep_dbl(&d, &P); ep_add(&s2p, &P, &P);
        printf("dbl==add(P,P): %d ; dbl on curve: %d\n", ep_eq(&d, &s2p), ep_on_curve(&d));
        return 0;
    }
    printf("no point found\n");
    return 1;
}
