#!/usr/bin/env python3
"""Emit include/elips/kss16_params.h for the KSS16 curve.

Everything is derived from the mother parameter x = 2^35 - 2^32 - 2^18 + 2^8 + 1
with the same formulas the original ELiPS KSS16 tree used
(src/curve_settings.c, generate_kss16_motherparam / generate_kss16_parameters),
and every emitted constant is re-asserted numerically here:

  p, r prime; (p+1-t) % r == 0; embedding degree exactly 16 (r | p^8+1 and
  r !| p^j-1 for j < 16); X^16 - 2 Rabin-irreducible over Fp; the Frobenius
  constants reproduce w^(i p); psi constants; the final-exponentiation split
  (p^8-1)*(p^8+1)/r is exact; the NAF of the loop parameter m = t-1.

The G1/G2 generators are NOT searched for here (that needs a full Fp16 scalar
multiplication, which is done in C by tools/kss16_gen); this file emits
placeholders that tools/kss16_gen overwrites with the verified values.

Run:  python3 tools/reference/gen_kss16_params.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kss16_ref import X, T, R, P, is_prime

W = 64
MASK = (1 << W) - 1
NLIMB = (P.bit_length() + 63) // 64          # 6 limbs
SEP = ",\n        "


def limbs(x, n=NLIMB):
    return SEP.join("UINT64_C(0x%016x)" % ((x >> (W * i)) & MASK) for i in range(n))


_R1 = pow(2 ** (W * NLIMB), 1, P)   # R mod p


def mont(x):
    """Montgomery form of a plain residue: x*R mod p.  Field-element constants
    in the header are stored in Montgomery form because every fp_t in memory
    is; exponents and scalars (ELIPS_ORDER, ELIPS_HARD_EXP, ...) stay plain."""
    return (x * _R1) % P


# ---- polynomial arithmetic mod (w^16 - 2), coefficients mod p --------------
def pmul(a, b):
    t = [0] * 31
    for i in range(16):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(16):
            t[i + j] = (t[i + j] + ai * b[j]) % P
    for k in range(30, 15, -1):
        t[k - 16] = (t[k - 16] + 2 * t[k]) % P
    return t[:16]


def ppow(a, e):
    r = [1] + [0] * 15
    b = a
    while e:
        if e & 1:
            r = pmul(r, b)
        b = pmul(b, b)
        e >>= 1
    return r


def basis(i):
    r = [0] * 16
    r[i] = 1
    return r


def naf(m):
    """Signed binary (NAF) digits of m, little-endian."""
    digits = []
    n = m
    while n:
        if n & 1:
            z = 2 - (n % 4)
            digits.append(z)
            n -= z
        else:
            digits.append(0)
        n >>= 1
    return digits


def check():
    assert is_prime(P) and is_prime(R)
    assert (P + 1 - T) % R == 0
    for j in range(1, 16):
        assert pow(P, j, R) != 1, "embedding degree < 16"
    assert pow(P, 8, R) == R - 1 and pow(P, 16, R) == 1
    # Rabin: X^(p^16) == X mod f and X^(p^8) != X mod f  =>  X^16-2 irreducible
    x16 = ppow(basis(1), P ** 16)
    assert x16 == basis(1)
    x8 = ppow(basis(1), P ** 8)
    assert x8 != basis(1)
    # final exp split exact
    assert (P ** 8 - 1) * ((P ** 8 + 1) // R) == (P ** 16 - 1) // R
    # Frobenius constants reproduce w^(i p)
    pm = P % 16
    q = (P - pm) // 16
    cw = pow(2, q, P)
    G = [pow(2, i * q + (i * pm) // 16, P) for i in range(16)]
    for i in range(16):
        lhs = ppow(basis(i), P)
        j = (i * pm) % 16
        rhs = [0] * 16
        rhs[j] = G[i]
        assert lhs == rhs, "frobenius constant wrong at i=%d" % i
    # p^8 Frobenius constants: p^8 = 1 (mod 16), so w^(i p^8) = G8[i] w^i
    # with G8[i] = 2^(i (p^8-1)/16) mod p.
    G8 = [pow(2, i * (P ** 8 - 1) // 16, P) for i in range(16)]
    for i in range(16):
        lhs = ppow(basis(i), P ** 8)
        rhs = [0] * 16
        rhs[i] = G8[i]
        assert lhs == rhs, "p^8 frobenius constant wrong at i=%d" % i
    # p^2 Frobenius = fro . fro: w^(i p^2) = G2[i] w^((9i) mod 16),
    # G2[i] = G[i]^p * G[(13i) mod 16] mod p.  Used for inversion via the
    # Fp16/Fp2 norm, Fp2 = Fp[w^8].
    G2 = [pow(G[i], P, P) * G[(pm * i) % 16] % P for i in range(16)]
    for i in range(16):
        lhs = ppow(basis(i), P ** 2)
        j = (i * pm * pm) % 16
        rhs = [0] * 16
        rhs[j] = G2[i]
        assert lhs == rhs, "p^2 frobenius constant wrong at i=%d" % i
    # psi constants: w^-4 = 2^-1 w^12, w^-6 = 2^-1 w^10
    inv2 = pow(2, P - 2, P)
    winv = ppow(basis(1), P ** 16 - 2)
    psix = ppow(winv, 4)
    psiy = ppow(winv, 6)
    e12 = basis(12); e12[12] = inv2
    e10 = basis(10); e10[10] = inv2
    assert psix == e12 and psiy == e10
    # eigenvalue relations mod r used by the subgroup test
    assert (T - P) % R == 1, "t - p == 1 mod r (KSS16-specific)"
    # FP_INV_FIX closes the 2^62 vs 2^64 gap in fp.c's divstep inversion.
    # fp.c runs INV_BLOCKS = ceil(3*FP_BITS/62) blocks; per block d,e get one
    # Montgomery step (factor R^-1 = 2^-64) while f,g shift by 2^-62, so the
    # total gap is 2^(2*INV_BLOCKS) and the fix in Montgomery form is
    # R * 2^(2*INV_BLOCKS) mod p  (verified against fp_params.h for BLS12-381:
    # FP_BITS=381 -> 19 blocks -> plain 2^422, matching the shipped header).
    import math
    fp_bits = (P.bit_length())
    inv_blocks = math.ceil(3 * fp_bits / 62)
    inv_fix = pow(2, W * NLIMB + 2 * inv_blocks, P)
    return pm, q, cw, G, G2, G8, psix, psiy, inv_fix


def main():
    pm, q, cw, G, G2, G8, psix, psiy, inv_fix = check()

    R2 = pow(2 ** (W * NLIMB), 2, P)
    R1 = pow(2 ** (W * NLIMB), 1, P)
    N0 = (-pow(P, -1, 2 ** W)) % 2 ** W

    m = T - 1
    digits = naf(m)
    # NAF can carry one position above bit_length-1 (e.g. when the top two
    # bits are 11), so take the last nonzero digit as the top.
    top = max(i for i, d in enumerate(digits) if d != 0)
    assert sum(d * 2 ** k for k, d in enumerate(digits)) == m
    loop_arr = ", ".join("%d" % d for d in digits[:top + 1])

    easy = P ** 8 - 1
    hard = (P ** 8 + 1) // R
    ehl = (easy.bit_length() + 63) // 64
    hhl = (hard.bit_length() + 63) // 64
    cwl = (cw.bit_length() + 63) // 64

    fro_g_block = SEP.join("{ " + limbs(mont(G[i])) + " }" for i in range(16))
    fro2_g_block = SEP.join("{ " + limbs(mont(G2[i])) + " }" for i in range(16))
    fro8_g_block = SEP.join("{ " + limbs(mont(G8[i])) + " }" for i in range(16))
    psi_x_block = SEP.join("{ " + limbs(mont(psix[i])) + " }" for i in range(16))
    psi_y_block = SEP.join("{ " + limbs(mont(psiy[i])) + " }" for i in range(16))

    out = f"""/* Generated by tools/reference/gen_kss16_params.py -- do not edit by hand.
 *
 * KSS16 (Kachisa-Schaefer-Scott, embedding degree 16), recovered from the
 * original ELiPS KSS16 tree. Mother parameter x = 2^35 - 2^32 - 2^18 + 2^8 + 1.
 *
 *   E / Fp : y^2 = x^3 + x          (j = 1728, a = 1)
 *   Fp2  = Fp[u]/(u^2 - 2)          (2 is a non-residue: p = 5 mod 8)
 *   Fp16 = Fp[w]/(w^16 - 2)         (Rabin-irreducible; Fp2 = Fp[w^8], u = w^8)
 *   G2 lives in ker(pi - [p]) inside E(Fp16)[r]; the twist embedding
 *   psi(x, y) = (x w^-4, y w^-6) = (x * 2^-1 w^12, y * 2^-1 w^10) maps the
 *   quartic twist E': y^2 = x^3 + u x onto it.
 *
 * R = 2^(64*{NLIMB}); FP_MONT_N0 = -p^-1 mod 2^64; FP_R2 = R^2 mod p;
 * FP_ONE = R mod p. Same names as fp_params.h so src/arith/fp.c compiles
 * unchanged against this header with FP_LIMBS = {NLIMB}.
 *
 * G1/G2 generators below are filled in by tools/kss16_gen (C), which finds
 * them with a full Fp16 scalar multiplication and verifies order r and the
 * Frobenius eigenvalue before writing them here.
 *
 * NOTE: the file is regenerated by tools/reference/gen_kss16_params.py, which
 * re-emits the generator placeholders; run tools/kss16_gen again afterwards
 * (or use its --keep-generators mode) to restore verified generator values.
 */
#ifndef ELIPS_KSS16_PARAMS_H
#define ELIPS_KSS16_PARAMS_H

#include <stdint.h>
#include <gmp.h>

/* Alias GMP's limb type rather than uint64_t. They are both 64 bits wide on
 * the platforms we target, but they are distinct C types (unsigned long vs
 * unsigned long long on LP64), and passing one where the other is expected
 * is an incompatible-pointer-types error under -Werror. The mpn_* calls in
 * fp.c need the real thing. */
typedef mp_limb_t limb_t;

#if GMP_LIMB_BITS != 64
#  error "These parameters are generated for 64-bit GMP limbs."
#endif

#define ELIPS_CURVE_NAME   "KSS16"
#define FP_LIMBS           {NLIMB}
#define FP_BITS            {P.bit_length()}
#define FP_MONT_N0         UINT64_C(0x{N0:016x})
/* y^2 = x^3 + x */
#define ELIPS_CURVE_B_SIGN (1)
#define ELIPS_CURVE_B      1
#define ELIPS_HAS_CURVE    1
#define ELIPS_FAMILY_KSS16 1

static const limb_t FP_MODULUS[{NLIMB}] = {{
        {limbs(P)}
}};
static const limb_t FP_R2[{NLIMB}] = {{
        {limbs(R2)}
}};
static const limb_t FP_ONE[{NLIMB}] = {{
        {limbs(R1)}
}};

/* Order of the r-torsion, r = (x^8 + 48 x^4 + 625)/61250. */
#define ELIPS_ORDER_BITS   {R.bit_length()}
static const limb_t ELIPS_ORDER[{NLIMB}] = {{
        {limbs(R)}
}};

/* Mother parameter x and the trace t = (2x^5 + 41x + 35)/35. */
#define ELIPS_X_BITS       {X.bit_length()}
static const limb_t ELIPS_X[{NLIMB}] = {{
        {limbs(X)}
}};
#define ELIPS_TRACE_BITS   {T.bit_length()}
static const limb_t ELIPS_TRACE[{NLIMB}] = {{
        {limbs(T)}
}};

/* Ate Miller loop parameter m = t - 1, NAF digits little-endian.
 * KSS16 has no shorter p^j mod r (p^8 = -1 mod r), so the plain ate loop
 * over t-1 is the optimal one; Hess's theorem gives non-degeneracy because
 * Q is in ker(pi - [p]) and t-1 = p mod r. */
#define ELIPS_LOOP_TOP     {top}
static const signed char ELIPS_LOOP[{top+1}] = {{ {loop_arr} }};

/* Final exponentiation (p^16-1)/r = (p^8-1) * (p^8+1)/r, split easy/hard.
 * The easy part p^8-1 is done as fro8(f) * f^-1, not by exponentiation. */
#define ELIPS_HARD_BITS    {hard.bit_length()}
#define ELIPS_HARD_LIMBS   {hhl}
static const limb_t ELIPS_HARD_EXP[{hhl}] = {{
        {limbs(hard, hhl)}
}};

/* Frobenius on Fp16 = Fp[w]/(w^16-2): p = 16*{q} + {pm}, so
 * w^p = CW * w^{pm} with CW = 2^{q} mod p, and for basis element i,
 * w^(i p) = FRO_G[i] * w^((i*{pm}) mod 16).  All field-element constants in
 * this file (FRO_G, FRO2_G, FRO8_G, PSI_X, PSI_Y, FP_*, EP_GEN_*) are stored
 * in MONTGOMERY form, because every fp_t in memory is; ELIPS_ORDER,
 * ELIPS_HARD_EXP, ELIPS_X, ELIPS_TRACE and the loop digits are plain. */
#define ELIPS_FRO_PMOD     {pm}
#define ELIPS_FRO_CW_BITS  {cw.bit_length()}
static const limb_t ELIPS_FRO_CW[{cwl}] = {{
        {limbs(cw, cwl)}
}};
static const limb_t ELIPS_FRO_G[16][{NLIMB}] = {{
        {fro_g_block}
}};
/* The p^2 Frobenius (two applications of the p Frobenius):
 * w^(i p^2) = FRO2_G[i] * w^((9i) mod 16).  Fp2 = Fp[w^8] is fixed by it. */
static const limb_t ELIPS_FRO2_G[16][{NLIMB}] = {{
        {fro2_g_block}
}};
/* The p^8 Frobenius: p^8 = 1 (mod 16), so it fixes every basis element and
 * multiplies coefficient i by ELIPS_FRO8_G[i] = 2^(i (p^8-1)/16) mod p.
 * Used for the easy part of the final exponentiation, f^(p^8-1) = fro8(f)/f. */
static const limb_t ELIPS_FRO8_G[16][{NLIMB}] = {{
        {fro8_g_block}
}};

/* Twist embedding psi: x -> x * w^-4 = x * (2^-1 w^12), y -> y * w^-6 = y * (2^-1 w^10).
 * Stored in Montgomery form like every fp_t. */
static const limb_t PSI_X[16][{NLIMB}] = {{
        {psi_x_block}
}};
static const limb_t PSI_Y[16][{NLIMB}] = {{
        {psi_y_block}
}};

/* Closes the 2^62 vs 2^64 gap in the divstep inversion (same role as
 * FP_INV_FIX in fp_params.h); Montgomery form. */
static const limb_t FP_INV_FIX[{NLIMB}] = {{
        {limbs(mont(inv_fix))}
}};

/* G1 generator on E(Fp), order r; G2 generator in E(Fp16), ker(pi-[p]).
 * Montgomery form (all fp_t are).  Written by tools/kss16_gen after
 * verification; regenerating this file resets them to the zero placeholder. */
static const limb_t EP_GEN_X[{NLIMB}] = {{
        {limbs(0)}
}};
static const limb_t EP_GEN_Y[{NLIMB}] = {{
        {limbs(0)}
}};
static const limb_t EP2_GEN_X[16][{NLIMB}] = {{
        {SEP.join("{ " + limbs(0) + " }" for _ in range(16))}
}};
static const limb_t EP2_GEN_Y[16][{NLIMB}] = {{
        {SEP.join("{ " + limbs(0) + " }" for _ in range(16))}
}};

#endif /* ELIPS_KSS16_PARAMS_H */
"""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "..", "..", "include", "elips", "kss16_params.h")
    path = os.path.normpath(path)
    with open(path, "w") as fh:
        fh.write(out)
    print("wrote", path)
    print("p = 0x%x" % P)
    print("r = 0x%x" % R)
    print("t = 0x%x" % T)
    print("loop top =", top, "digits:", loop_arr[:80], "...")


if __name__ == "__main__":
    main()
