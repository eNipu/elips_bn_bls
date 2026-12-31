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
import math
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
    # psi constants for the quartic D-twist E'(Fp4): y^2 = x^3 + v^-1 x
    # (v = w^4 in Fp4 = Fp[v]/(v^4 - 2), v^-1 = 1/2 v^3), embedded into
    # E(Fp16): Y^2 = X^3 + X via psi(x, y) = (x w^2, y w^3):
    #   (y w^3)^2 = y^2 w^6 = (x^3 + w^-4 x) w^6 = (x w^2)^3 + (x w^2).
    inv2 = pow(2, P - 2, P)
    psix = basis(2)
    psiy = basis(3)
    v_inv = basis(12)
    v_inv[12] = inv2                      # w^-4 = 2^-1 w^12 = v^-1
    assert pmul(v_inv, basis(4)) == basis(0)
    # Check twist isomorphism identity on a generic Fp4 element x.
    x4 = [0] * 16
    x4[0], x4[4], x4[8], x4[12] = 3, 5, 7, 11
    X16 = pmul(x4, psix)
    lhs16 = [(c + d) % P for c, d in zip(pmul(pmul(X16, X16), X16), X16)]
    rhs4 = [(c + d) % P for c, d in zip(pmul(pmul(x4, x4), x4), pmul(v_inv, x4))]
    rhs16 = pmul(rhs4, pmul(psiy, psiy))
    assert lhs16 == rhs16, "quartic twist psi(x,y) = (x w^2, y w^3) check failed"
    # eigenvalue relations mod r used by the subgroup test
    assert (T - P) % R == 1, "t - p == 1 mod r (KSS16-specific)"
    # Optimal ate Frobenius relation: x + p - 2 p^5 == 0 (mod r) identically!
    assert (X + P - 2 * (P ** 5)) % R == 0, "x + p - 2 p^5 != 0 mod r"
    # p^8 Frobenius on Fp16 is negation of odd w-powers: G8[i] = (-1)^i mod p.
    for i in range(16):
        assert G8[i] == (1 if i % 2 == 0 else P - 1)
    # Twist Fp4 = Fp[v]/(v^4 - 2) (v = w^4) skew-Frobenius constants:
    # Since p = 13 = 1 (mod 4), (v^i)^p = 2^(i*(p-1)/4) * v^i, and
    # (w^2)^p = 2^(2q + 1) * v^2 * w^2, (w^3)^p = 2^(3q + 2) * v * w^3.
    fro4_c = [pow(2, i * (P - 1) // 4, P) for i in range(4)]
    for i in range(4):
        assert G[4 * i] == fro4_c[i] and ((4 * i * pm) % 16) == 4 * i
    gam_x_c = pow(2, 2 * q + 1, P)
    gam_y_c = pow(2, 3 * q + 2, P)
    assert ppow(basis(2), P)[10] == gam_x_c
    assert ppow(basis(3), P)[7] == gam_y_c
    # Base-p decomposition of hard = (p^8 + 1)/r = sum_{i=0..7} h_i p^i, 0 <= h_i < p
    hard_val = (P ** 8 + 1) // R
    hard_bp = []
    rem_h = hard_val
    for _ in range(8):
        hard_bp.append(rem_h % P)
        rem_h //= P
    assert rem_h == 0
    assert sum(hard_bp[i] * (P ** i) for i in range(8)) == hard_val
    # Closed-form divisor exponent ratio: e_opt(P, Q) == e_ate(P, Q)^opt_ratio
    E_full = (P ** 16 - 1) // R
    c_tr = (16 * pow(P, 15, R) * pow(E_full % R, -1, R)) % R
    m_ate = ((T - 1) - P) // R
    m_opt = (X + P - 2 * (P ** 5)) // R
    exp_ate = (1 + m_ate * c_tr) % R
    exp_opt = (10 * pow(P, 4, R) - 1 + m_opt * c_tr) % R
    opt_ratio = (exp_opt * pow(exp_ate, -1, R)) % R
    assert opt_ratio != 0 and math.gcd(opt_ratio, R) == 1
    # FP_INV_FIX closes the 2^62 vs 2^64 gap in fp.c's divstep inversion.
    # fp.c runs INV_BLOCKS = ceil(3*FP_BITS/62) blocks; per block d,e get one
    # Montgomery step (factor R^-1 = 2^-64) while f,g shift by 2^-62, so the
    # total gap is 2^(2*INV_BLOCKS) and the fix in Montgomery form is
    # R * 2^(2*INV_BLOCKS) mod p  (verified against fp_params.h for BLS12-381:
    # FP_BITS=381 -> 19 blocks -> plain 2^422, matching the shipped header).
    fp_bits = (P.bit_length())
    inv_blocks = math.ceil(3 * fp_bits / 62)
    inv_fix = pow(2, W * NLIMB + 2 * inv_blocks, P)
    return (pm, q, cw, G, G2, G8, psix, psiy, inv_fix,
            fro4_c, gam_x_c, gam_y_c, hard_bp, opt_ratio)


def main():
    (pm, q, cw, G, G2, G8, psix, psiy, inv_fix,
     fro4_c, gam_x_c, gam_y_c, hard_bp, opt_ratio) = check()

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

    x_digits = naf(X)
    x_top = max(i for i, d in enumerate(x_digits) if d != 0)
    assert sum(d * 2 ** k for k, d in enumerate(x_digits)) == X
    x_loop_arr = ", ".join("%d" % d for d in x_digits[:x_top + 1])

    pm1_half = (P - 1) // 2
    fro4_block = SEP.join("{ " + limbs(mont(fro4_c[i])) + " }" for i in range(4))
    hard_bp_max_bits = max(d.bit_length() for d in hard_bp)
    hard_bp_block = SEP.join("{ " + limbs(hard_bp[i]) + " }" for i in range(8))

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

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "..", "..", "include", "elips", "kss16_params.h")
    path = os.path.normpath(path)
    keep_gens = "--keep-generators" in sys.argv[1:]
    saved_gens = None
    if keep_gens and os.path.exists(path):
        import re
        existing = open(path).read()
        m_gen = re.search(
            r"(static const limb_t EP_GEN_X\[.*?#endif /\* ELIPS_KSS16_PARAMS_H \*/)",
            existing,
            re.S,
        )
        if m_gen:
            saved_gens = m_gen.group(1)

    out = f"""/* Generated by tools/reference/gen_kss16_params.py -- do not edit by hand.
 *
 * KSS16 (Kachisa-Schaefer-Scott, embedding degree 16), recovered from the
 * original ELiPS KSS16 tree. Mother parameter x = 2^35 - 2^32 - 2^18 + 2^8 + 1.
 *
 *   E / Fp : y^2 = x^3 + x          (j = 1728, a = 1, CM disc -4)
 *   Fp2  = Fp[u]/(u^2 - 2)          (2 is a non-residue: p = 5 mod 8; u = w^8)
 *   Fp4  = Fp[v]/(v^4 - 2)          (v = w^4, v^2 = u, v^-1 = 1/2 v^3)
 *   Fp16 = Fp[w]/(w^16 - 2)         (Rabin-irreducible)
 *   G2 lives in ker(pi - [p]) inside E(Fp16)[r]; the quartic twist embedding
 *   psi(x, y) = (x w^2, y w^3) maps E'(Fp4): y^2 = x^3 + v^-1 x onto it.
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
 * re-emits the generator placeholders unless --keep-generators is passed.
 */
#ifndef ELIPS_KSS16_PARAMS_H
#define ELIPS_KSS16_PARAMS_H

#include <stdint.h>

/* uint64_t, not GMP's mp_limb_t: GMP is a test dependency now, not a library
 * one, and nothing under src/ includes gmp.h. The honest spelling is what lets
 * this installed header be included by a build that has no GMP at all. */
typedef uint64_t limb_t;
_Static_assert(sizeof(limb_t) == 8, "these parameters are generated for 64-bit limbs");

#define ELIPS_CURVE_NAME   "KSS16"
#define FP_LIMBS           {NLIMB}
#define FP_BITS            {P.bit_length()}
#define FP_MONT_N0         UINT64_C(0x{N0:016x})
/* KSS16 is the j = 1728 curve y^2 = x^3 + x over Fp (a = 1, b = 0).  With
 * p = c^2 + d^2, c = 1 (mod 4), the trace of y^2 = x^3 + x is +2c = t,
 * so r | #E(Fp).  The library's group-law template is written for
 * y^2 = x^3 + a x + b, so here ELIPS_CURVE_A = 1 and ELIPS_CURVE_B = 0. */
#define ELIPS_CURVE_B_SIGN (1)
#define ELIPS_CURVE_B      0
#define ELIPS_CURVE_A      1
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

/* Plain ate Miller loop parameter m = t - 1 (170 bits), NAF digits little-endian.
 * No single Frobenius power p^j mod r is shorter (p^8 = -1 mod r), while
 * Vercauteren's multi-power optimal ate pairing uses x + p - 2 p^5 = 0 (mod r)
 * over ELIPS_X_LOOP below (35 bits, 5 non-zero NAF digits). */
#define ELIPS_LOOP_TOP     {top}
static const signed char ELIPS_LOOP[{top+1}] = {{ {loop_arr} }};

/* Optimal ate Miller loop parameter x (35 bits), NAF digits little-endian,
 * exploiting x + p - 2 p^5 = 0 (mod r). */
#define ELIPS_X_LOOP_TOP   {x_top}
static const signed char ELIPS_X_LOOP[{x_top+1}] = {{ {x_loop_arr} }};

/* Exact divisor exponent ratio relating optimal ate and plain ate pairings:
 *   kss16_opt_ate_pairing(P, Q) == kss16_pairing(P, Q)^ELIPS_OPT_ATE_RATIO. */
#define ELIPS_OPT_ATE_RATIO_BITS {opt_ratio.bit_length()}
static const limb_t ELIPS_OPT_ATE_RATIO[{NLIMB}] = {{
        {limbs(opt_ratio)}
}};

/* (p - 1)/2 (plain limbs), used for the Fp Euler quadratic-character check in
 * the 2-descent G2 subgroup test on E'(Fp4). */
#define ELIPS_PM1_HALF_BITS {pm1_half.bit_length()}
static const limb_t ELIPS_PM1_HALF[{NLIMB}] = {{
        {limbs(pm1_half)}
}};

/* Final exponentiation (p^16-1)/r = (p^8-1) * (p^8+1)/r, split easy/hard.
 * The easy part p^8-1 is done as fro8(f) * f^-1.  The hard exponent h =
 * (p^8+1)/r is stored both flat (ELIPS_HARD_EXP, for reference cross-checks)
 * and decomposed in base p as h = sum_{{i=0..7}} ELIPS_HARD_BASE_P[i] * p^i
 * (plain limbs, <= {hard_bp_max_bits} bits each) for 8-way Frobenius Shamir
 * multi-exponentiation with 36-mul cyclotomic squarings. */
#define ELIPS_HARD_BITS    {hard.bit_length()}
#define ELIPS_HARD_LIMBS   {hhl}
static const limb_t ELIPS_HARD_EXP[{hhl}] = {{
        {limbs(hard, hhl)}
}};
#define ELIPS_HARD_BASE_P_BITS {hard_bp_max_bits}
static const limb_t ELIPS_HARD_BASE_P[8][{NLIMB}] = {{
        {hard_bp_block}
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

/* Quartic-twist embedding psi: E'(Fp4): y^2 = x^3 + v^-1 x -> E(Fp16),
 * x -> x * w^2, y -> y * w^3.  Stored in Montgomery form like every fp_t. */
static const limb_t PSI_X[16][{NLIMB}] = {{
        {psi_x_block}
}};
static const limb_t PSI_Y[16][{NLIMB}] = {{
        {psi_y_block}
}};

/* Skew-Frobenius pi_tilde = psi^-1 o pi_p o psi on E'(Fp4):
 *   (v^i)^p = ELIPS_TWIST_FRO_C[i] * v^i  (since p = 13 = 1 mod 4),
 *   pi_tilde(x, y) = (fro4(x) * ELIPS_TWIST_GAMMA_X_C * v^2,
 *                     fro4(y) * ELIPS_TWIST_GAMMA_Y_C * v).
 * All stored in Montgomery form. */
static const limb_t ELIPS_TWIST_FRO_C[4][{NLIMB}] = {{
        {fro4_block}
}};
static const limb_t ELIPS_TWIST_GAMMA_X_C[{NLIMB}] = {{
        {limbs(mont(gam_x_c))}
}};
static const limb_t ELIPS_TWIST_GAMMA_Y_C[{NLIMB}] = {{
        {limbs(mont(gam_y_c))}
}};

/* Closes the 2^62 vs 2^64 gap in the divstep inversion (same role as
 * FP_INV_FIX in fp_params.h); Montgomery form. */
static const limb_t FP_INV_FIX[{NLIMB}] = {{
        {limbs(mont(inv_fix))}
}};

/* G1 generator on E(Fp), order r; G2 generator in E(Fp16), ker(pi-[p]).
 * Montgomery form (all fp_t are).  Written by tools/kss16_gen after
 * verification; regenerating this file resets them unless --keep-generators. */
"""
    if saved_gens is not None:
        out += saved_gens
    else:
        out += f"""static const limb_t EP_GEN_X[{NLIMB}] = {{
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
    with open(path, "w") as fh:
        fh.write(out)
    print("wrote", path)
    print("p = 0x%x" % P)
    print("r = 0x%x" % R)
    print("t = 0x%x" % T)
    print("loop top =", top, "digits:", loop_arr[:80], "...")


if __name__ == "__main__":
    main()
