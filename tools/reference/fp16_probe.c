/* Quick probe: is fp16_sqrt correct?  Square random elements, sqrt them,
 * verify.  Also check fp16_exp against a small known exponent. */
#include <stdio.h>
#include <string.h>
#include "elips/fp.h"
#include "elips/fp16.h"
#include "elips/kss16_params.h"

int main(void)
{
    fp16_t a, b, s, s2, r;
    int ok = 0, fail = 0;
    for (int t = 0; t < 20; t++) {
        for (int i = 0; i < 16; i++) if (fp_rand(a[i])) return 2;
        fp16_sqr(s, a);                 /* s is a square */
        if (!fp16_sqrt(r, s)) { fail++; continue; }
        fp16_sqr(s2, r);
        if (fp16_eq(s2, s)) ok++; else fail++;
    }
    printf("fp16_sqrt: ok=%d fail=%d\n", ok, fail);

    /* fp16_exp small exponent: a^3 = a*a*a */
    for (int i = 0; i < 16; i++) if (fp_rand(a[i])) return 2;
    limb_t e[1] = { 3 };
    fp16_exp(r, a, e, 64);
    fp16_mul(b, a, a); fp16_mul(b, b, a);
    printf("fp16_exp(a,3)==a^3: %d\n", fp16_eq(r, b));

    /* frobenius: fro^16 = id, fro multiplicative on random elems */
    fp16_t f, f2, ab;
    for (int i = 0; i < 16; i++) { if (fp_rand(a[i])) return 2; if (fp_rand(b[i])) return 2; }
    fp16_frobenius(f, a);
    for (int i = 1; i < 16; i++) fp16_frobenius(f, f);
    printf("fro^16 == id: %d\n", fp16_eq(f, a));
    fp16_mul(ab, a, b);
    fp16_frobenius(f, ab);
    fp16_frobenius(f2, a); fp16_t f3; fp16_frobenius(f3, b); fp16_mul(f2, f2, f3);
    printf("fro multiplicative: %d\n", fp16_eq(f, f2));
    fp16_add(ab, a, b);
    fp16_frobenius(f, ab);
    fp16_add(f2, a, b); fp16_frobenius(f2, f2);
    printf("fro additive: %d\n", fp16_eq(f, f2));
    return 0;
}
