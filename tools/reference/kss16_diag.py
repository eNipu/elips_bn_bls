#!/usr/bin/env python3
"""Diagnose the KSS16 G2 construction step by step (fast, Fp2 only)."""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kss16_ref import (X, T, R, P, sqrt_mod, f16, f16_mul, f16_add, f16_sub,
                       f16_one, f16_eq, f16_fro, f16_inv, lift_fp2,
                       f2, f2_add, f2_sub, f2_mul, f2_inv, f2_eq, f2_is_zero,
                       f2_sqrt, ec16_add, ec16_mul, ec16_fro)

random.seed(5)

T2 = T * T - 2 * P
H2 = (P * P + 1 - T2) // R
BETA = (T - P) % R
print("t mod r      = 0x%x" % (T % R))
print("p mod r      = 0x%x" % (P % R))
print("t-p mod r    = 0x%x" % BETA)
print("2p mod r     = 0x%x" % (2 * P % R))
print("t2 mod r     = 0x%x" % (T2 % R))
print("-t2 mod r    = 0x%x" % ((-T2) % R))
# Frobenius char poly on E(Fp2): pi2^2 - t2 pi2 + p^2 = 0. Eigenvalues of
# pi (p-Frob) restricted to E(Fp2) base-extended: roots of z^2 - t z + p = 0
# are... on E[r], pi has eigenvalues p and t-p (since pi^2 - t pi + p = 0
# and #E=p+1-t means pi acts with char poly z^2 - t z + p on E[r]).
# On E(Fp2)[r] = E[r] (all r-torsion is Fp2-rational since r | p^2+1-t2),
# the Fp2-Frobenius pi2 = pi^2 acts as [t2 - p^2... ] hmm: pi2 = pi^2,
# and on E[r], pi^2 = t*pi - p, so pi2 eigenvalues are t*p - p^2 and
# (t-p)*p - p^2 = tp - p^2 - ... let's just compute numerically below.


def ec2_add(Pt, Qt):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if f2_eq(x1, x2) and f2_is_zero(f2_add(y1, y2)):
        return None
    if f2_eq(x1, x2) and f2_eq(y1, y2):
        lam = f2_mul(f2_add(f2_mul((3, 0), f2_mul(x1, x1)), (1, 0)),
                     f2_inv(f2_add(y1, y1)))
    else:
        lam = f2_mul(f2_sub(y2, y1), f2_inv(f2_sub(x2, x1)))
    x3 = f2_sub(f2_sub(f2_mul(lam, lam), x1), x2)
    return (x3, f2_sub(f2_mul(lam, f2_sub(x1, x3)), y1))


def ec2_mul(Pt, k):
    Rr = None
    Q = Pt
    while k:
        if k & 1:
            Rr = ec2_add(Rr, Q)
        Q = ec2_add(Q, Q)
        k >>= 1
    return Rr


# find an E(Fp2)[r] point on y^2=x^3+x
found = None
for trial in range(300):
    xc = (random.randrange(1, P), random.randrange(0, P))
    rhs = f2_add(f2_mul(f2_mul(xc, xc), xc), xc)
    y = f2_sqrt(rhs)
    if y is None:
        continue
    S2 = ec2_mul((xc, y), H2)
    if S2 is None:
        continue
    if ec2_mul(S2, R) is None:
        found = S2
        print("E(Fp2)[r] point found at trial", trial)
        break
assert found is not None
S2 = found

# lift and check pi (p-Frobenius) action on the lifted point
S16 = (lift_fp2(S2[0]), lift_fp2(S2[1]))
piS = ec16_fro(S16)
for lam_name, lam in [("p", P % R), ("t-p", BETA), ("2p", 2 * P % R),
                      ("t2-2p... ", None)]:
    if lam is None:
        continue
    if ec16_mul(S16, lam) is not None and f16_eq(ec16_mul(S16, lam)[0], piS[0]) \
       and f16_eq(ec16_mul(S16, lam)[1], piS[1]):
        print("pi(S) == [%s mod r] S  <== eigenvalue" % lam_name)

# project: Q = (pi - [beta]) S for each candidate beta
for beta in [P % R, BETA, T % R, (2 * P) % R]:
    Q = ec16_add(piS, ec16_mul(S16, R - beta))
    if Q is None:
        print("beta=%s: projection is O" % hex(beta))
        continue
    if ec16_mul(Q, R) is not None:
        print("beta=0x%x: not in E[r]" % beta)
        continue
    piQ = ec16_fro(Q)
    for lam_name, lam in [("p", P % R), ("t-p", BETA)]:
        lq = ec16_mul(Q, lam)
        if lq is not None and f16_eq(piQ[0], lq[0]) and f16_eq(piQ[1], lq[1]):
            print("beta=0x%x: Q in ker(pi-[%s])" % (beta, lam_name))
