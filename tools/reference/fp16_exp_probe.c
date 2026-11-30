/* Isolate fp16_exp on 5405-bit exponents: a^(2^64) via exp vs 64 sqrs,
 * a^Q via exp vs exp with different bit counts, on random and fixed bases. */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "elips/fp.h"
#include "elips/fp16.h"
#include "elips/random.h"
#include "elips/kss16_params.h"

#define WL FP_LIMBS
#define W16 86

static void w_mul_ww(limb_t *r, const limb_t *a, int an, const limb_t *b, int bn)
{
    for (int i = 0; i < an; i++) {
        unsigned __int128 c = 0;
        for (int j = 0; j < bn; j++) {
            unsigned __int128 s = (unsigned __int128)a[i] * b[j] + r[i + j] + c;
            r[i + j] = (limb_t)s;
            c = s >> 64;
        }
        int k = i + bn;
        while (c && k < an + bn) {
            unsigned __int128 s = (unsigned __int128)r[k] + c;
            r[k] = (limb_t)s;
            c = s >> 64;
            k++;
        }
    }
}

int main(void)
{
    limb_t p[WL]; memset(p, 0, sizeof p); memcpy(p, FP_MODULUS, sizeof(fp_t));
    printf("p top limb: %016llx, p[0]: %016llx\n", (unsigned long long)p[WL-1], (unsigned long long)p[0]);
    limb_t qm1[W16]; memset(qm1, 0, sizeof qm1); qm1[0] = 1;
    for (int i = 0; i < 16; i++) {
        limb_t nx[2 * W16]; memset(nx, 0, sizeof nx);
        w_mul_ww(nx, p, WL, qm1, W16);
        printf("iter %d: nx[86]=%016llx nx[87]=%016llx qm1[85]=%016llx\n", i, (unsigned long long)nx[86], (unsigned long long)nx[87], (unsigned long long)qm1[85]);
        memcpy(qm1, nx, W16 * sizeof(limb_t));
    }
    qm1[0] -= 1;
    int qb = W16 * 64;
    while (qb > 0 && !((qm1[qb >> 6] >> ((qb - 1) & 63)) & 1)) qb--;
    printf("q-1 bits: %d\n", qb);
    for (int i = 5390; i < 5512; i++) {
        int limb = i >> 6;
        if (limb >= W16) { printf("bit %d is PAST END (limb %d >= %d)\n", i, limb, W16); continue; }
        int bit = (qm1[limb] >> (i & 63)) & 1;
        if (bit) printf("set bit %d (limb %d off %d) qm1[limb]=%016llx\n", i, limb, i & 63, (unsigned long long)qm1[limb]);
    }
    printf("sizeof(qm1)=%zu W16*8=%d\n", sizeof(qm1), W16 * 8);
    /* cross-check with GMP-free mpz-style check: recompute p^16-1 via w_mul_ww chain
     * into a second buffer and compare */
    {
        limb_t alt[W16]; memset(alt, 0, sizeof alt); alt[0] = 1;
        for (int i = 0; i < 16; i++) {
            limb_t nx[2 * W16]; memset(nx, 0, sizeof nx);
            w_mul_ww(nx, p, WL, alt, W16);
            memcpy(alt, nx, W16 * sizeof(limb_t));
        }
        alt[0] -= 1;
        printf("alt == qm1: %d\n", memcmp(alt, qm1, sizeof qm1) == 0);
        int altb = W16 * 64;
        while (altb > 0 && !((alt[altb >> 6] >> ((altb - 1) & 63)) & 1)) altb--;
        printf("alt bits: %d\n", altb);
    }
    printf("qm1[85]=%016llx qm1[84]=%016llx\n", (unsigned long long)qm1[85], (unsigned long long)qm1[84]);
    /* bit 5410 (=5411-1) is in limb 84, bit 50 */
    printf("bit 5410 of qm1: %d\n", (int)((qm1[84] >> 50) & 1));
    printf("bits 5504-1=5503: limb 85 bit 63: %d\n", (int)((qm1[85] >> 63) & 1));

    fp16_t a, r1, r2, r3;
    for (int i = 0; i < 16; i++) if (fp_rand(a[i])) return 2;

    /* 1. a^(2^64): exp with e=2^64, 65 bits, vs 64 squarings */
    limb_t e64[W16]; memset(e64, 0, sizeof e64); e64[1] = 1;
    fp16_exp(r1, a, e64, 65);
    fp16_copy(r2, a);
    for (int i = 0; i < 64; i++) fp16_sqr(r2, r2);
    printf("exp(a,2^64) == a^(2^64): %d\n", fp16_eq(r1, r2));
    /* 1b. a^(2^64) with ebits=5500 (extra high zero bits) must equal the 65-bit call */
    fp16_exp(r3, a, e64, 5500);
    printf("exp(a,2^64,65) == exp(a,2^64,5500): %d\n", fp16_eq(r1, r3));
    /* 1c. a^(2^63): exp e=2^63,64 bits vs 63 squarings */
    limb_t e63[W16]; memset(e63, 0, sizeof e63); e63[0] = 0; e63[1] = 0; /* 2^63 = bit 63 of limb 0 */
    e63[0] = (limb_t)1 << 63;
    fp16_exp(r1, a, e63, 64);
    fp16_copy(r2, a);
    for (int i = 0; i < 63; i++) fp16_sqr(r2, r2);
    printf("exp(a,2^63,64) == a^(2^63): %d\n", fp16_eq(r1, r2));
    /* 1d. same but ebits = 5500 */
    fp16_exp(r3, a, e63, 5500);
    printf("exp(a,2^63,64) == exp(a,2^63,5500): %d\n", fp16_eq(r1, r3));

    /* 2. a^((q-1)/2) twice: exp(e, qb-1) then square, vs exp(q-1, qb) */
    limb_t half[W16];
    for (int i = 0; i < W16; i++) {
        limb_t lo = (i + 1 < W16) ? qm1[i + 1] : 0;
        half[i] = (qm1[i] >> 1) | (lo << 63);
    }
    fp16_exp(r1, a, half, qb - 1);
    fp16_sqr(r2, r1);
    fp16_exp(r1, a, qm1, qb);
    printf("(a^((q-1)/2))^2 == a^(q-1): %d\n", fp16_eq(r1, r2));
    printf("a^(q-1) == 1: %d\n", fp16_is_one(r1));

    /* 3. reproducibility with different ebits: exp(a, qm1, qb) vs exp(a, qm1, qb+1) — top bit 0 so equal */
    fp16_exp(r2, a, qm1, qb + 1);
    printf("exp(qb) == exp(qb+1) (top bit zero): %d\n", fp16_eq(r1, r2));

    /* 4. chunk test: a^(2^5405) = 1 iff... skip; instead a^(qm1 >> 6) via shift vs exp */
    limb_t Q[W16];
    for (int i = 0; i < W16; i++) {
        int src = i + 6; limb_t v = 0;
        if (src / 64 < W16) v = (qm1[src / 64] >> (src % 64));
        limb_t hi = ((src + 1) / 64 < W16) ? (qm1[(src + 1) / 64] << (64 - (src % 64))) : 0;
        if ((src % 64) == 0) hi = 0;
        Q[i] = v | hi;
    }
    int Qb = qb - 6;
    fp16_exp(r1, a, Q, Qb);
    fp16_exp(r3, a, Q, Qb + 1);
    printf("exp(a,Q,Qb) == exp(a,Q,Qb+1): %d (Qb topbit=%d)\n", fp16_eq(r1, r3), (int)((Q[(Qb-1)>>6] >> ((Qb-1)&63)) & 1));
    /* top bit of Q at position Qb-1 is 1, so exp with Qb+1 multiplies by a once more.
     * Verify: exp(a,Q,Qb+1) == exp(a,Q,Qb)*a */
    fp16_t r5; fp16_mul(r5, r1, a);
    printf("exp(a,Q,Qb+1) == exp(a,Q,Qb)*a: %d\n", fp16_eq(r3, r5));
    /* so compute a^(64Q) = a^(q-1) via exp(a, 64Q, Qb+7): 64Q = Q << 6 */
    limb_t Q64[W16]; memset(Q64, 0, sizeof Q64);
    for (int i = 0; i < W16; i++) {
        int src = i - 6; limb_t v = 0;
        if (src >= 0 && src / 64 < W16) v = (Q[src / 64] << (src % 64));
        limb_t lo = (src - 1 >= 0 && (src - 1) / 64 < W16) ? (Q[(src - 1) / 64] >> (64 - (src % 64))) : 0;
        if (src >= 0 && (src % 64) == 0) lo = 0;
        if (i < W16) Q64[i] = v | lo;
    }
    fp16_t r6; fp16_exp(r6, a, Q64, Qb + 6);
    fp16_exp(r2, a, qm1, qb);
    printf("exp(a, Q<<6, Qb+6) == a^(q-1): %d\n", fp16_eq(r6, r2));
    /* (a^Q)^64 == a^(q-1) ? */
    fp16_t r4; fp16_copy(r4, r1);
    for (int i = 0; i < 6; i++) fp16_sqr(r4, r4);
    fp16_exp(r2, a, qm1, qb);
    printf("(a^Q)^64 == a^(q-1): %d\n", fp16_eq(r4, r2));
    /* exp(a, Q, Qb) vs exp(a, Q, W16*64): extra high zero bits shouldn't matter */
    fp16_exp(r3, a, Q, W16 * 64);
    printf("exp(a,Q,Qb) == exp(a,Q,full): %d\n", fp16_eq(r1, r3));
    return 0;
}
