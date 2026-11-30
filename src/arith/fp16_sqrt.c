/*
 * Fp16 square root and Euler criterion for the KSS16 curve.
 *
 * #Fp16* = p^16 - 1.  With p = 5 (mod 8): v2(p-1) = 2 and every factor
 * p^(2^j) + 1 for j >= 0 has v2 = 1 (p^2 = 1 mod 4 makes p^(2^j)+1 = 2 mod 4
 * for j >= 1, and p+1 = 6 mod 8), so v2(p^16 - 1) = 2 + 15 = 17.  Tonelli-
 * Shanks then needs the odd part Q = (p^16-1)/2^17 and one non-residue.
 *
 * The wide-integer helpers below (w_bits, w_mul_ww) are plain little-endian
 * limb arithmetic on public values only -- the field size, never a secret.
 */
#include "elips/fp16.h"
#include "elips/random.h"
#include <stdio.h>
#include <string.h>

#define W16 16  /* limbs in p^16: 16*64 = 1024 >= 5411? no -- need 85; WL=16 is for p^2 */

/* p^16 needs ceil(5411/64) = 85 limbs. */
#define WP 85

static int w_bits(const limb_t *a, int n)
{
    for (int i = n - 1; i >= 0; i--)
        if (a[i]) {
            int b = 0;
            limb_t t = a[i];
            while (t) { b++; t >>= 1; }
            return i * 64 + b;
        }
    return 0;
}

/* r[0..an+bn) = a[0..an) * b[0..bn), schoolbook with 128-bit accumulation. */
static void w_mul_ww(limb_t *r, const limb_t *a, int an, const limb_t *b, int bn)
{
    for (int i = 0; i < an + bn; i++) r[i] = 0;
    for (int i = 0; i < an; i++) {
        limb_t c = 0;
        for (int j = 0; j < bn; j++) {
            unsigned __int128 s = (unsigned __int128)a[i] * b[j] + r[i + j] + c;
            r[i + j] = (limb_t)s;
            c = (limb_t)(s >> 64);
        }
        int k = i + bn;
        while (c && k < an + bn) {
            unsigned __int128 s = (unsigned __int128)r[k] + c;
            r[k] = (limb_t)s;
            c = (limb_t)(s >> 64);
            k++;
        }
    }
}

/* p^16 - 1 into q[0..WP) (q = p^16 - 1, then caller shifts). */
static void p16_minus_1(limb_t *q)
{
    limb_t p[6];
    memcpy(p, FP_MODULUS, sizeof p);
    memset(q, 0, WP * sizeof(limb_t));
    q[0] = 1;
    for (int i = 0; i < 16; i++) {
        limb_t nx[2 * WP];
        w_mul_ww(nx, p, 6, q, WP);
        memcpy(q, nx, WP * sizeof(limb_t));
    }
    q[0] -= 1;   /* p odd => p^16 odd => low limb >= 1, no borrow */
}

static void wide_rshift(limb_t *r, const limb_t *a, int n, int s)
{
    for (int i = 0; i < n; i++) {
        limb_t v = 0;
        for (int k = 0; k < 64; k++) {
            int sb = i * 64 + k + s;
            if (sb / 64 < n && ((a[sb / 64] >> (sb % 64)) & 1))
                v |= (limb_t)1 << k;
        }
        r[i] = v;
    }
}

int fp16_is_square(const fp16_t a)
{
    limb_t q[WP];
    p16_minus_1(q);
    int bits = w_bits(q, WP);
    limb_t half[WP];
    wide_rshift(half, q, WP, 1);
    fp16_t r;
    fp16_exp(r, a, half, bits - 1);
    return fp16_is_one(r);
}

int fp16_sqrt(fp16_t r, const fp16_t a)
{
    if (fp16_is_zero(a)) { fp16_set_zero(r); return 1; }
    if (!fp16_is_square(a)) return 0;

    limb_t q[WP];
    p16_minus_1(q);                          /* q = p^16 - 1 */
    int S = 0;
    while (((q[S >> 6] >> (S & 63)) & 1) == 0) S++;
    int qbits = w_bits(q, WP);
    limb_t Q[WP];
    wide_rshift(Q, q, WP, S);                /* Q = q / 2^S, odd */
    int Qbits = qbits - S;

    /* find a non-residue: try the basis elements w^i, then random */
    fp16_t z;
    int found = 0;
    fp16_t one; fp16_set_one(one);
    for (int i = 1; i < 16 && !found; i++) {
        fp16_set_zero(z); fp_set_one(z[i]);
        fp16_t e; fp16_exp(e, z, Q, Qbits);
        if (!fp16_eq(e, one)) found = 1;
    }
    for (int trial = 0; trial < 100 && !found; trial++) {
        for (int i = 0; i < 16; i++) if (fp_rand(z[i])) return 0;
        fp16_t e; fp16_exp(e, z, Q, Qbits);
        if (!fp16_eq(e, one)) found = 1;
    }
    if (!found) return 0;

    fp16_t c;
    fp16_exp(c, z, Q, Qbits);                /* c = z^Q, order 2^S */

    /* r = a^((Q+1)/2) */
    limb_t Qp1[WP];
    memcpy(Qp1, Q, sizeof Qp1);
    limb_t carry = 1;
    for (int i = 0; i < WP && carry; i++) {
        limb_t s = Qp1[i] + carry;
        carry = (s < Qp1[i]) ? 1 : 0;
        Qp1[i] = s;
    }
    limb_t Qhalf[WP];
    wide_rshift(Qhalf, Qp1, WP, 1);
    int Qhbits = w_bits(Qhalf, WP);
    fp16_exp(r, a, Qhalf, Qhbits);

    /* Tonelli-Shanks loop */
    fp16_t t;
    fp16_exp(t, a, Q, Qbits);
    int s = S;
    while (!fp16_eq(t, one)) {
        fp16_t tt; fp16_copy(tt, t);
        int i;
        for (i = 1; i < s; i++) {
            fp16_sqr(tt, tt);
            if (fp16_eq(tt, one)) break;
        }
        if (i >= s) return 0;
        fp16_t b; fp16_copy(b, c);
        for (int j = 0; j < s - i - 1; j++) fp16_sqr(b, b);
        fp16_t b2; fp16_sqr(b2, b);
        fp16_mul(r, r, b);
        fp16_mul(t, t, b2);
        fp16_copy(c, b2);
        s = i;
    }
    return 1;
}
