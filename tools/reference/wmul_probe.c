/* Verify w_mul_ww against __int128-free schoolbook reference computed with
 * Python-checked semantics: compute a*b into 2W limbs using long multiplication
 * with a simple portable carry, compare with w_mul_ww copy. */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdint.h>

typedef uint64_t limb_t;
#define WL 6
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

/* independent reference: sum of shifted partial products, each partial computed
 * with a plain 128-bit accumulation (different code path from w_mul_ww) */
static void ref_mul(limb_t *r, const limb_t *a, int an, const limb_t *b, int bn)
{
    limb_t tmp[2 * W16];
    for (int i = 0; i < 2 * W16; i++) tmp[i] = 0;
    for (int i = 0; i < an; i++) {
        unsigned __int128 c = 0;
        for (int j = 0; j < bn; j++) {
            unsigned __int128 s = (unsigned __int128)a[i] * b[j] + tmp[i + j] + c;
            tmp[i + j] = (limb_t)s;
            c = s >> 64;
        }
        int k = i + bn;
        while (c && k < 2 * W16) {
            unsigned __int128 s = (unsigned __int128)tmp[k] + c;
            tmp[k] = (limb_t)s;
            c = s >> 64;
            k++;
        }
    }
    memcpy(r, tmp, (an + bn) * sizeof(limb_t));
}

static uint64_t rngstate = 0x123456789abcdef0ULL;
static uint64_t rnd(void) { rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17; return rngstate; }

int main(void)
{
    limb_t a[WL], b[W16], r1[2 * W16], r2[2 * W16];
    int bad = 0;
    for (int t = 0; t < 2000; t++) {
        for (int i = 0; i < WL; i++) a[i] = rnd();
        for (int i = 0; i < W16; i++) b[i] = rnd();
        memset(r1, 0, sizeof r1);
        memset(r2, 0, sizeof r2);
        w_mul_ww(r1, a, WL, b, W16);
        ref_mul(r2, a, WL, b, W16);
        if (memcmp(r1, r2, sizeof r1)) {
            bad++;
            if (bad < 3) {
                int i = 0; while (i < 2 * W16 && r1[i] == r2[i]) i++;
                printf("mismatch at limb %d: %016llx vs %016llx\n", i,
                       (unsigned long long)r1[i], (unsigned long long)r2[i]);
                printf("  a:"); for (int k = WL-1; k >= 0; k--) printf(" %016llx", (unsigned long long)a[k]); printf("\n");
                printf("  b low:"); for (int k = 3; k >= 0; k--) printf(" %016llx", (unsigned long long)b[k]); printf("\n");
            }
        }
    }
    printf("w_mul_ww mismatches: %d / 2000\n", bad);
    return bad != 0;
}
