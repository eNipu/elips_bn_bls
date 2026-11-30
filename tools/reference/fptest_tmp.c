#include <stdio.h>
#include <string.h>
#include <stdint.h>
#define ELIPS_CURVE_KSS16 1
#include "elips/fp.h"
#include "elips/ec.h"

static void fp_mont_small(fp_t r, limb_t v){ fp_set_zero(r); r[0]=v; fp_mul(r,r,FP_R2); }

int main(void){
    fp_t xa; fp_mont_small(xa, 5);
    fp_t lhs; fp_sqr(lhs, xa); fp_mul(lhs, lhs, xa); fp_add(lhs, lhs, xa);  /* 130 */
    limb_t e[FP_LIMBS], pm[FP_LIMBS];
    memcpy(pm, FP_MODULUS, sizeof pm);
    limb_t carry=3;
    for (int i=0;i<FP_LIMBS;i++){limb_t tt=pm[i]+carry; carry=(tt<pm[i])?1:0; pm[i]=tt;}
    for (int i=0;i<FP_LIMBS;i++){limb_t lo=(i+1<FP_LIMBS)?pm[i+1]:0; e[i]=(pm[i]>>3)|(lo<<61);}
    fp_t y; fp_exp(y, lhs, e, FP_BITS);
    ep_t P; ep_from_affine(&P, xa, y);
    printf("ep_on_curve: %d\n", ep_on_curve(&P));
    /* replicate template exactly: lhs = Y^2 * Z; rhs = X^3 + Z^3*b */
    fp_t L, R, z3, b;
    fp_mul(L, P.y, P.y); fp_mul(L, L, P.z);
    fp_mul(R, P.x, P.x); fp_mul(R, R, P.x);
    fp_mul(z3, P.z, P.z); fp_mul(z3, z3, P.z);
    ep_curve_b(b);
    fp_mul(z3, z3, b);
    fp_add(R, R, z3);
    printf("template: L==R? %d\n", fp_eq(L, R));
    limb_t l[6];
    fp_to_limbs(l, L); printf("L low=%llx  ", (unsigned long long)l[0]);
    fp_to_limbs(l, R); printf("R low=%llx\n", (unsigned long long)l[0]);
    fp_to_limbs(l, P.z); printf("P.z low=%llx\n", (unsigned long long)l[0]);
    fp_to_limbs(l, b); printf("b low=%llx\n", (unsigned long long)l[0]);
    /* check P.x == xa */
    printf("P.x==xa? %d  P.y==y? %d\n", fp_eq(P.x, xa), fp_eq(P.y, y));
    return 0;
}
