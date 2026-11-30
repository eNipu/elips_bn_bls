#!/usr/bin/env python3
"""KSS16 oracle v6 -- G2 = ker(pi - [t-p]) projected from E(Fp2)[r].

Verified numerically: on E(Fp2)[r] (base-extended), pi acts as [t-p] (since
t-p = 1 mod r here! t-p ≡ 1 mod r because r | t-p-1). So E(Fp2)[r] IS
ker(pi - [1])... and ker(pi - [p]) lives in the OTHER eigenspace, reachable
by projecting with (pi - [1]): Q = (pi - [1])S.

Wait: t-p ≡ 1 mod r, so beta = t-p ≡ 1. Projecting with (pi-[1]) kills the
ker(pi-[1]) component and leaves ker(pi-[p]). Let's do Q = pi(S) - S.
Then the ate loop for the eigenspace ker(pi-[p]) uses loop parameter... the
ate pairing for eigenvalue lambda is f_{lambda,Q} with lambda ≡ p? Standard:
for Q in ker(pi - [lambda]), ate is f_{lambda', Q} where lambda' = ... For
KSS16 with k=16, the ate pairing uses m = t-1 with Q in ker(pi-[p]) because
p ≡ t-1... check: p mod r vs t-1 mod r: t-1 mod r = 0x...d59, p mod r same!
p ≡ t-1 (mod r) since t-p ≡ 1. So ker(pi-[p]) = ker(pi-[t-1]). The ate loop
m = t-1 over Q in ker(pi-[p]) is exactly right.
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kss16_ref import (X, T, R, P, sqrt_mod,
                       f16, f16_mul, f16_add, f16_sub, f16_one, f16_is_one,
                       f16_is_zero, f16_eq, f16_fro, f16_pow, f16_inv,
                       lift_fp, lift_fp2,
                       f2, f2_add, f2_sub, f2_mul, f2_inv, f2_eq, f2_is_zero,
                       f2_sqrt, ec_mul, ec16_add, ec16_mul, ec16_fro, find_g1)

random.seed(31337)

A16 = lift_fp(1)
C3 = lift_fp(3)
T2 = T * T - 2 * P
H2 = (P * P + 1 - T2) // R
assert (P * P + 1 - T2) % R == 0
assert (T - P) % R == 1, "expect t-p = 1 mod r"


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


def find_g2():
    for trial in range(300):
        xc = (random.randrange(1, P), random.randrange(0, P))
        rhs = f2_add(f2_mul(f2_mul(xc, xc), xc), xc)
        y = f2_sqrt(rhs)
        if y is None:
            continue
        S2 = ec2_mul((xc, y), H2)
        if S2 is None or ec2_mul(S2, R) is not None:
            continue
        S16 = (lift_fp2(S2[0]), lift_fp2(S2[1]))
        # project onto ker(pi - [p]) = ker(pi - [t-1]): Q = pi(S) - [1]S = pi(S)-S
        Q = ec16_add(ec16_fro(S16), ec16_mul(S16, R - 1))
        if Q is None or ec16_mul(Q, R) is not None:
            continue
        piQ = ec16_fro(Q)
        pQ = ec16_mul(Q, P % R)
        if f16_eq(piQ[0], pQ[0]) and f16_eq(piQ[1], pQ[1]):
            return Q, S2
    raise RuntimeError("no G2")


def miller(Ppt, Qpt, m):
    f = f16_one()
    Rpt = Qpt
    for b in bin(m)[3:]:
        xR, yR = Rpt
        lam = f16_mul(f16_add(f16_mul(C3, f16_mul(xR, xR)), A16),
                      f16_inv(f16_add(yR, yR)))
        x2 = f16_sub(f16_sub(f16_mul(lam, lam), xR), xR)
        y2 = f16_sub(f16_mul(lam, f16_sub(xR, x2)), yR)
        l = f16_sub(f16_sub(Ppt[1], yR), f16_mul(lam, f16_sub(Ppt[0], xR)))
        v = f16_sub(Ppt[0], x2)
        f = f16_mul(f16_mul(f, f), f16_mul(l, f16_inv(v)))
        Rpt = (x2, y2)
        if b == '1':
            xR, yR = Rpt
            xQ, yQ = Qpt
            lam = f16_mul(f16_sub(yQ, yR), f16_inv(f16_sub(xQ, xR)))
            x3 = f16_sub(f16_sub(f16_mul(lam, lam), xR), xQ)
            y3 = f16_sub(f16_mul(lam, f16_sub(xR, x3)), yR)
            l = f16_sub(f16_sub(Ppt[1], yR), f16_mul(lam, f16_sub(Ppt[0], xR)))
            v = f16_sub(Ppt[0], x3)
            f = f16_mul(f, f16_mul(l, f16_inv(v)))
            Rpt = (x3, y3)
    return f


def f16_fro8(a):
    for _ in range(8):
        a = f16_fro(a)
    return a


HARD = (P ** 8 + 1) // R


def final_exp(f):
    g = f16_mul(f16_fro8(f), f16_inv(f))
    return f16_pow(g, HARD)


def main():
    print("finding G2 = ker(pi-[p]) via Q = pi(S)-S ...")
    G2, S2 = find_g2()
    print("G2 found.")
    print("S2.x = (0x%x, 0x%x)" % S2[0])
    print("S2.y = (0x%x, 0x%x)" % S2[1])
    print("G2 x coeffs at:", [i for i in range(16) if G2[0][i]])
    print("G2 y coeffs at:", [i for i in range(16) if G2[1][i]])

    G1 = find_g1()
    print("G1.x = 0x%x" % G1[0])
    print("G1.y = 0x%x" % G1[1])
    P16 = (lift_fp(G1[0]), lift_fp(G1[1]))

    def ate(Pp, Qq):
        return final_exp(miller(Pp, Qq, T - 1))

    def tate(Pp, Qq):
        return final_exp(miller(Qq, Pp, R))

    print("== ate ==")
    e = ate(P16, G2)
    print("e != 1:", not f16_is_one(e))
    print("e^r == 1:", f16_is_one(f16_pow(e, R)))
    a, b = 31, 11
    print("e(aP,Q)==e^a :", f16_eq(ate(ec16_mul(P16, a), G2), f16_pow(e, a)))
    print("e(P,bQ)==e^b :", f16_eq(ate(P16, ec16_mul(G2, b)), f16_pow(e, b)))
    print("e(aP,bQ)==e^ab:",
          f16_eq(ate(ec16_mul(P16, a), ec16_mul(G2, b)), f16_pow(e, a * b)))
    P2 = ec16_mul(P16, 5)
    print("e(P1+P2,Q)==e(P1,Q)e(P2,Q):",
          f16_eq(ate(ec16_add(P16, P2), G2), f16_mul(e, ate(P2, G2))))

    print("== tate ==")
    et = tate(P16, G2)
    print("tate e != 1:", not f16_is_one(et))
    print("tate e^r == 1:", f16_is_one(f16_pow(et, R)))
    print("tate e(2P,Q)==e^2:",
          f16_eq(tate(ec16_mul(P16, 2), G2), f16_pow(et, 2)))

    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "kss16_kat.txt")
    with open(out, "w") as fh:
        fh.write("# KSS16 ate e(G1,G2), Fp16=Fp[w]/(w^16-2), coeffs w^0..w^15\n")
        fh.write("# G1.x = 0x%x\n# G1.y = 0x%x\n" % G1)
        for i in range(16):
            fh.write("gx[%d] = 0x%085x\n" % (i, G2[0][i]))
        for i in range(16):
            fh.write("gy[%d] = 0x%085x\n" % (i, G2[1][i]))
        for i in range(16):
            fh.write("c[%d] = 0x%085x\n" % (i, e[i]))
    print("wrote", out)
    print("== KAT e(G1,G2) ==")
    for i in range(16):
        print("c[%2d] = 0x%085x" % (i, e[i]))


if __name__ == "__main__":
    main()
