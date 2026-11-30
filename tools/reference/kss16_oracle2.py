#!/usr/bin/env python3
"""KSS16 oracle v2: search quartic twists d in Fp2*/(Fp2*)^4 (all 4 reps) for
r-torsion AND the eigenvalue condition pi(psi(Q)) == [p] psi(Q), using a
properly chosen isomorphism s with s^4 = 1/d (s exists iff d is a 4th power;
else try d*g for g in reps, or use the sextic-style route). Prints everything.
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kss16_ref import (X, T, R, P, A, is_prime, sqrt_mod,
                       f16, f16_mul, f16_add, f16_sub, f16_one, f16_is_one,
                       f16_eq, f16_fro, f16_pow, f16_inv,
                       f2, f2_add, f2_sub, f2_mul, f2_inv, f2_eq, f2_is_zero,
                       f2_sqrt, lift_fp, lift_fp2, ec_add, ec_mul,
                       ec16_add, ec16_mul, ec16_fro, find_g1)

random.seed(424242)

N2 = P * P - 1
N16 = P ** 16 - 1


def f2pow(b, e):
    r = (1, 0)
    while e:
        if e & 1:
            r = f2_mul(r, b)
        b = f2_mul(b, b)
        e >>= 1
    return r


def make_ec2(d):
    def add(Pt, Qt):
        if Pt is None:
            return Qt
        if Qt is None:
            return Pt
        x1, y1 = Pt
        x2, y2 = Qt
        if f2_eq(x1, x2) and f2_is_zero(f2_add(y1, y2)):
            return None
        if f2_eq(x1, x2) and f2_eq(y1, y2):
            lam = f2_mul(f2_add(f2_mul((3, 0), f2_mul(x1, x1)), d),
                         f2_inv(f2_add(y1, y1)))
        else:
            lam = f2_mul(f2_sub(y2, y1), f2_inv(f2_sub(x2, x1)))
        x3 = f2_sub(f2_sub(f2_mul(lam, lam), x1), x2)
        return (x3, f2_sub(f2_mul(lam, f2_sub(x1, x3)), y1))

    def mul(Pt, k):
        Rr = None
        Q = Pt
        while k:
            if k & 1:
                Rr = add(Rr, Q)
            Q = add(Q, Q)
            k >>= 1
        return Rr
    return add, mul


# find generator of Fp2*/(Fp2*)^4
g = None
for _ in range(200):
    cand = (random.randrange(1, P), random.randrange(0, P))
    if f2pow(cand, N2 // 4) != (1, 0):
        g = cand
        break
assert g is not None
reps = [f2pow(g, i) for i in range(4)]

# quartic twist traces over Fp2
t2 = T * T - 2 * P
c0 = T // 2
assert T % 2 == 0
d0sq = P - c0 * c0
import math
s = 2 * math.isqrt(d0sq)
assert s * s == 4 * P - T * T
cands = [t2, -t2, T * s, -T * s]
good = [c for c in cands if (P * P + 1 - c) % R == 0]
print("good traces:", [("t2" if c == t2 else "-t2" if c == -t2 else
                        "ts" if c == T * s else "-ts") for c in good])
print("2p mod r = 0x%x" % (2 * P % R))

# 4th root in Fp16 of a lifted Fp2 element a (a = 1/d): write e = (N16/4)/? ;
# use: a^((N16+3)/4 ... ) -- instead compute s = a^m where m = inverse of 4
# mod (odd part of N16). N16/4 has factor 4^? ; do it properly:
t = N16
while t % 4 == 0:
    t //= 4
m4 = pow(4, -1, t)


def f16_4th_root(a):
    s = f16_pow(a, m4)
    return s if f16_eq(f16_pow(s, 4), a) else None


def psi_general(pt, d):
    a = lift_fp2(f2_inv(d))
    s = f16_4th_root(a)
    if s is None:
        return None
    s2i = f16_inv(f16_mul(s, s))
    s3i = f16_inv(f16_mul(f16_mul(s, s), s))
    x, y = pt
    return (f16_mul(lift_fp2(x), s2i), f16_mul(lift_fp2(y), s3i))


for d in reps:
    for c in good:
        h = (P * P + 1 - c) // R
        add, mul = make_ec2(d)
        found = 0
        for trial in range(40):
            xc = (random.randrange(1, P), random.randrange(0, P))
            rhs = f2_add(f2_mul(f2_mul(xc, xc), xc), f2_mul(d, xc))
            y = f2_sqrt(rhs)
            if y is None:
                continue
            S = mul((xc, y), h)
            if S is None or mul(S, R) is not None:
                continue
            found += 1
            Q16 = psi_general(S, d)
            if Q16 is None:
                print("d=%d-th rep: psi not defined (d not 4th power)"
                      % reps.index(d))
                continue
            assert ec16_mul(Q16, R) is None
            piQ = ec16_fro(Q16)
            pQ = ec16_mul(Q16, P)
            ok = f16_eq(piQ[0], pQ[0]) and f16_eq(piQ[1], pQ[1])
            print("rep %d, c=%s, trial %d: r-torsion found, pi(Q)==[p]Q: %s"
                  % (reps.index(d), "t2" if c == t2 else "other", trial, ok))
            if ok:
                print("G2' on twist d = (0x%x, 0x%x):" % d)
                print("  x = (0x%x, 0x%x)" % S[0])
                print("  y = (0x%x, 0x%x)" % S[1])
                # sparsity of psi image
                x, yy = Q16
                xs = [i for i in range(16) if x[i]]
                ys = [i for i in range(16) if yy[i]]
                print("  psi x coeffs at:", xs, " y coeffs at:", ys)
                sys.exit(0)
        print("rep %d c=%s: %d r-torsion points tried" %
              (reps.index(d), "t2" if c == t2 else "other", found))
print("no eigenvalue match found")
