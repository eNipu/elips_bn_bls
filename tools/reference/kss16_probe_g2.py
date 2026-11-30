#!/usr/bin/env python3
"""Probe: find the correct quartic-twist trace t2' (r | p^2+1-t2'), find a
r-torsion point on E': y^2 = x^3 + u x over Fp2 (u^2 = 2), lift via
psi(x,y) = (x w^-4, y w^-6) into E(Fp16), and verify pi(Q) = [p]Q there.
Prints plain-hex constants for the C generator tool."""
import random, sys
sys.path.insert(0, "tools/reference")
from kss16_ref import (X, T, R, P, A, DELTA, U, is_prime, sqrt_mod,
                       f16_mul, f16_add, f16_sub, f16_one, f16_is_one, f16_eq,
                       f16_fro, f16_pow, f16_inv, f2_add, f2_sub, f2_mul,
                       f2_inv, f2_eq, f2_sqrt, lift_fp, lift_fp2, psi,
                       ec16_add, ec16_mul, ec16_fro, ec_add, ec_mul,
                       ec2_add, ec2_mul, TW_A, PSI_X, PSI_Y)

random.seed(20261130)

assert (P + 1 - T) % R == 0
q = P * P
t2 = T * T - 2 * P
s2sq = 4 * q - t2 * t2
s2 = sqrt_mod(s2sq, P)
assert s2 is not None

cands = [t2, -t2, (t2 + 2 * s2) // 2, (t2 - 2 * s2) // 2,
         (-t2 + 2 * s2) // 2, (-t2 - 2 * s2) // 2]
t2p = None
for c in cands:
    n = q + 1 - c
    if n > 0 and n % R == 0:
        t2p = c
        print("twist trace candidate t2' = %s (r | p^2+1-t2')" %
              ("t2" if c == t2 else "-t2" if c == -t2 else "(t2+-2s2)/2 variant"))
        print("t2' = 0x%x" % (t2p % (1 << 700)))
        break
assert t2p is not None, "no twist trace divisible by r"
h2 = (q + 1 - t2p) // R
print("h2 = (p^2+1-t2')/r: %d bits" % h2.bit_length())

# sanity: which curve equation do the candidates correspond to?
# E': y^2 = x^3 + u x.  Check #E'(Fp2) via t2' by finding a point.
G2p = None
for xa in range(1, 3000):
    for xb in range(0, 3000):
        xc = (xa, xb)
        rhs = f2_add(f2_mul(f2_mul(xc, xc), xc), f2_mul(TW_A, xc))
        y = f2_sqrt(rhs)
        if y is None:
            continue
        Pt = (xc, y)
        G = ec2_mul(Pt, h2)
        if G is not None and ec2_mul(G, R) is None:
            G2p = G
            break
    if G2p:
        break
assert G2p is not None, "no r-torsion point on E'(Fp2) found"
print("G2'.x = (0x%x, 0x%x)" % G2p[0])
print("G2'.y = (0x%x, 0x%x)" % G2p[1])

# lift via psi into E(Fp16)
Q16 = psi(G2p)
assert ec16_mul(Q16, R) is None, "psi(Q) not r-torsion"
pQ = ec16_mul(Q16, P)
fr = ec16_fro(Q16)
assert f16_eq(fr[0], pQ[0]) and f16_eq(fr[1], pQ[1]), "pi(Q) != [p]Q"
print("psi(G2') in E(Fp16): order r, pi(Q) = [p]Q: OK")

# also check on-curve y^2 = x^3 + x in Fp16
x, y = Q16
lhs = f16_mul(y, y)
rhs = f16_add(f16_mul(f16_mul(x, x), x), x)
assert f16_eq(lhs, rhs), "not on E(Fp16)"
print("psi(G2') on E(Fp16): y^2 == x^3 + x: OK")

print("== G2 (Fp16, plain coeffs w^0..w^15) ==")
for i in range(16):
    print("qx[%2d] = 0x%085x" % (i, Q16[0][i]))
for i in range(16):
    print("qy[%2d] = 0x%085x" % (i, Q16[1][i]))

# G1 verified constants from the earlier probe
G1 = (0x7a4126100a3d85d6bfc78d64518fb358c2965d45a29c8068954e40b5d3327f46bd3d9eee9f631743cf04,
      0x1de3a07770490250c0ec83df2ae91678e8ffa42f2bd48bac9b386988f5ffa8282453612edaa52a6edaecc)
assert ec_mul(G1, R) is None
rhs = (pow(G1[0], 3, P) + G1[0]) % P
assert pow(G1[1], 2, P) == rhs
print("G1 verified: on curve, order r")
print("G1.x = 0x%x" % G1[0])
print("G1.y = 0x%x" % G1[1])
