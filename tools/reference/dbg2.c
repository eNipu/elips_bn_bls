#include "elips/ec.h"
#include <stdio.h>
#include <string.h>
static int wbits(const limb_t *a, int n){int b=n*64;while(b>0&&!((a[(b-1)>>6]>>((b-1)&63))&1))b--;return b;}
int main(void){
    limb_t xv = 170253;
    fp_t xa, rhs;
    fp_set_zero(xa); xa[0]=xv; fp_mul(xa,xa,FP_R2);
    fp_sqr(rhs,xa); fp_mul(rhs,rhs,xa); fp_add(rhs,rhs,xa);
    limb_t p[FP_LIMBS]; memcpy(p,FP_MODULUS,sizeof p);
    limb_t pn[FP_LIMBS]; memcpy(pn,p,sizeof pn);
    unsigned __int128 c=3;
    for(int i=0;i<FP_LIMBS;i++){unsigned __int128 s=(unsigned __int128)pn[i]+(c&0xffffffffffffffffULL);pn[i]=(limb_t)s;c=s>>64;}
    for(int i=0;i<FP_LIMBS;i++){limb_t hi=(i+1<FP_LIMBS)?pn[i+1]:0;pn[i]=(pn[i]>>3)|(hi<<61);}
    int eb=wbits(pn,FP_LIMBS);
    fp_t yv; fp_exp(yv,rhs,pn,eb);
    fp_t chk; fp_sqr(chk,yv);
    if(!fp_eq(chk,rhs)){
        limb_t pm1[FP_LIMBS]; memcpy(pm1,p,sizeof pm1);
        limb_t borrow=1; for(int i=0;i<FP_LIMBS&&borrow;i++){limb_t t=pm1[i]-borrow;borrow=(pm1[i]<borrow)?1:0;pm1[i]=t;}
        for(int i=0;i<FP_LIMBS;i++){limb_t hi=(i+1<FP_LIMBS)?pm1[i+1]:0;pm1[i]=(pm1[i]>>2)|(hi<<62);}
        int wb=wbits(pm1,FP_LIMBS);
        fp_t two; fp_set_zero(two); two[0]=2; fp_mul(two,two,FP_R2);
        fp_t w; fp_exp(w,two,pm1,wb);
        fp_mul(yv,yv,w); fp_sqr(chk,yv);
    }
    printf("y^2==x^3+x: %d\n", fp_eq(chk,rhs));
    ep_t P; ep_from_affine(&P,xa,yv);
    printf("on_curve: %d\n", ep_on_curve(&P));
    fp_t x2,num,den,din,lam,x3,y3;
    fp_sqr(x2,xa); fp_add(num,x2,x2); fp_add(num,num,x2); fp_add(num,num,FP_ONE);
    fp_add(den,yv,yv); fp_inv(din,den); fp_mul(lam,num,din);
    fp_sqr(x3,lam); fp_sub(x3,x3,xa); fp_sub(x3,x3,xa);
    fp_sub(y3,xa,x3); fp_mul(y3,lam,y3); fp_sub(y3,y3,yv);
    ep_t D; ep_dbl(&D,&P);
    printf("ep_dbl matches affine [2]P: %d\n", fp_eq(D.x,x3)&&fp_eq(D.y,y3)&&fp_eq(D.z,FP_ONE));
    ep_t rP; ep_mul(&rP,&P,ELIPS_ORDER,ELIPS_ORDER_BITS);
    printf("[r]P inf (ep_mul): %d\n", ep_is_infinity(&rP));
    ep_t acc; ep_set_infinity(&acc);
    for(int i=ELIPS_ORDER_BITS-1;i>=0;i--){
        ep_t t2; ep_dbl(&t2,&acc); acc=t2;
        if((ELIPS_ORDER[i>>6]>>(i&63))&1){ ep_t t3; ep_add(&t3,&acc,&P); acc=t3; }
    }
    printf("[r]P inf (affine ladder): %d\n", ep_is_infinity(&acc));
    return 0;
}
