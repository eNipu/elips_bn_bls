#!/usr/bin/env python3
"""KSS16 oracle v7 -- G2 from random E(Fp16) point via cofactor + projection.

Route: random point R on E(Fp16) (sqrt via Fp16 exponentiation is slow, so
instead take R = (x, y) with x random Fp16 and y = sqrt... too slow).
Faster: use the Fp4 subfield Fp[w^4] (w^4 = s, s^4 = 2): Fp4 = Fp[s]/(s^4-2)
is a subfield of Fp16, and 4 | p^4-1, so random Fp4 points are easy-ish.
Even simpler: take random Fp2 point S on the QUARTIC TWIST y^2 = x^3 + u x
(u = w^8), multiply by its cofactor h2' = (p^2+1-c)/r for the right twist
trace c, lift via psi, and that lands in ker(pi-[p]) directly if the twist
is the right one.

We computed: on E(Fp2)[r] (base ext), pi = [1]. The other eigenspace
ker(pi-[p]) has pi=[p]. Points there are NOT Fp2-rational. The twist E_u
has #E_u(Fp2) = p^2+1-c with c ≡ ... we need c such that the Fp2-Frobenius
pi2 = pi^2 acts as [c - ...]. For Q on twist lifted to E(Fp16): pi(psi(Q))
= psi(pi2(Q)) * (correction). Simplest: brute force over the 4 quartic
twists d in reps, find r-torsion, lift with psi_d, and TEST pi(psi(Q)) ==
[p] psi(Q). Did that in oracle2: only d=1 had r-torsion and it failed.

So: construct directly in Fp16. To avoid slow Fp16 sqrt: note w^4 = s and
Fp4 = Fp[s]/(s^4-2) ⊂ Fp16. Take random Fp4 point: sqrt in Fp4 via
Tonelli (p^4-1 = 2^s q). Fp4 ops = 4 fp ops, fast enough.
Then R in E(Fp4) ⊂ E(Fp16). Multiply by cofactor h16 = (p^16-1)/r ... that's
huge but ec16_mul is ~5411 doublings ~ each doubling ~ 20 f16 ops... too
slow in Python. Instead multiply by h4 = (p^4-1)/r? Is r | p^4-1? No:
k=16 means r ∤ p^4-1. #E(Fp4) = p^4+1-t4 with t4 = t^2-2p^2 ... does r
divide #E(Fp4)? r | p^8+1, so r | p^16-1 but not p^4-1. #E(Fp4) = prod over
d | 4 of Phi_d(p)... r divides Phi_16(p) = p^8+1 only. So E(Fp4) has no
r-torsion. Need Fp8 or Fp16 points.

Alternative: twist E_u over Fp2 has #E_u(Fp2) = p^2+1-c where the 4 quartic
twist traces are {±t2, ±t*s}. We need c ≡ 2p (mod r)?? For psi(Q) in
ker(pi-[p]): pi(psi(Q)) = [p] psi(Q). psi intertwines pi with pi2 (Frob on
Fp2) composed with the twist automorphism. Numerically in oracle2 rep d=1
(trace t2) gave pi=[1]. Let's just scan ALL Fp2 curves y^2 = x^3 + d x for
d over all 4 reps, find r-torsion, lift, test eigenvalue. oracle2 did that
and only rep 0 had r-torsion. Hmm, but the eigenvalue test failed.

Actually the right statement: for the ate pairing with loop m=t-1 and
Q in ker(pi-[p]), we need pi(Q) = [p]Q. Note p ≡ t-1 (mod r). On
E(Fp2)[r] we found pi=[t-p]=[1]. The complementary eigenspace ker(pi-[p])
= ker(pi-[t-1]). To project: Q = (pi - [1])R for R in E[r] NOT Fp2-rational.
Get R from a random E(Fp16) point times cofactor — slow in Python but we can
use the TWIST: points on E_u(Fp2) lifted by psi are in E(Fp16) and have
order dividing #E_u(Fp2). If #E_u(Fp2) = p^2+1-c with r | that, then
[h]psi(P) is r-torsion. The 4 quartic traces: t2, -t2, ts, -ts. Only t2 had
r | p^2+1-c. But maybe I should also try c = t*s variants where the twist
is y^2 = x^3 + d x with d a quartic non-residue — the trace of THAT twist
is one of the 4 values, and r | p^2+1-c only for c=t2. So the twist with
r-torsion is the one with trace t2 = base-extended?? That means E(Fp2) itself
(base extended) contains the r-torsion — consistent with r | p^2+1-t2.

So E(Fp2)[r] = E[r] entirely (all r-torsion is Fp2-rational). Then
ker(pi-[p]) ⊂ E(Fp2)[r] and pi acts as... we found pi=[1]=[t-p] on the
points we sampled. Both eigenvalues p and t-p=1: since pi^2-1 = 0 on
E(Fp2)[r]?? pi^2(S)=S means pi^2=[1], so eigenvalues are ±1. But char
poly of pi on E[r] is z^2 - t z + p; mod r, with p ≡ t-1: z^2 - t z + t - 1
= (z-1)(z-(t-1)) = (z-1)(z-p). So eigenvalues 1 and p=t-1. Points with
eigenvalue p exist in E(Fp2)[r] (half the space). Our projection Q=pi(S)-S
killed the eigenvalue-1 part but gave O, meaning S was purely eigenvalue 1.
Just need a different S! Multiply: the eigenspaces are ker(pi-1) and
ker(pi-p). Sample random S in E(Fp2)[r] until pi(S) != S, then project.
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
assert (T - P) % R == 1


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
        piS = ec16_fro(S16)
        if f16_eq(piS[0], S16[0]) and f16_eq(piS[1], S16[1]):
            continue  # eigenvalue 1; skip
        # project onto ker(pi - [p]): Q = (pi - [1]) S
        Q = ec16_add(piS, ec16_mul(S16, R - 1))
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
    print("finding G2 = ker(pi-[p]) ...")
    G2, S2 = find_g2()
    print("G2 found. S2 (Fp2 preimage):")
    print("  S2.x = (0x%x, 0x%x)" % S2[0])
    print("  S2.y = (0x%x, 0x%x)" % S2[1])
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
