#!/usr/bin/env python3
"""KSS16 oracle v3: construct G2 in ker(pi - [p]) subset E(Fp16)[r] directly.

Route: random R in E(Fp16). h = (p^16-1)/r. T = [h]R in E[r]. Then
Q = (pi - [beta]) T with beta = t - p mod r projects onto ker(pi - [p])
(nonzero since pi has eigenvalues p and beta=t-p on E[r], distinct mod r).
Verify rQ = O and pi(Q) = [p]Q. Then run the ate loop with this Q and check
bilinearity + non-degeneracy, cross-check with Tate using an Fp-rational P.
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kss16_ref import (X, T, R, P, A,
                       f16, f16_mul, f16_add, f16_sub, f16_one, f16_is_one,
                       f16_eq, f16_fro, f16_pow, f16_inv, lift_fp,
                       ec_add, ec_mul, ec16_add, ec16_mul, ec16_fro, find_g1)

random.seed(777)

C3 = lift_fp(3)
A16 = lift_fp(A)
EASY = P ** 8 - 1
HARD = (P ** 8 + 1) // R
assert EASY * HARD == (P ** 16 - 1) // R
BETA = (T - P) % R


def miller_fast(Ppt, Qpt, m):
    num = f16_one()
    den = f16_one()
    Rpt = Qpt
    for b in bin(m)[3:]:
        xR, yR = Rpt
        lam = f16_mul(f16_add(f16_mul(C3, f16_mul(xR, xR)), A16),
                      f16_inv(f16_add(yR, yR)))
        x2 = f16_sub(f16_sub(f16_mul(lam, lam), xR), xR)
        y2 = f16_sub(f16_mul(lam, f16_sub(xR, x2)), yR)
        l = f16_sub(f16_sub(Ppt[1], yR), f16_mul(lam, f16_sub(Ppt[0], xR)))
        v = f16_sub(Ppt[0], x2)
        num = f16_mul(f16_mul(num, num), l)
        den = f16_mul(f16_mul(den, den), v)
        Rpt = (x2, y2)
        if b == '1':
            xR, yR = Rpt
            xQ, yQ = Qpt
            lam = f16_mul(f16_sub(yQ, yR), f16_inv(f16_sub(xQ, xR)))
            x3 = f16_sub(f16_sub(f16_mul(lam, lam), xR), xQ)
            y3 = f16_sub(f16_mul(lam, f16_sub(xR, x3)), yR)
            l = f16_sub(f16_sub(Ppt[1], yR), f16_mul(lam, f16_sub(Ppt[0], xR)))
            v = f16_sub(Ppt[0], x3)
            num = f16_mul(num, l)
            den = f16_mul(den, v)
            Rpt = (x3, y3)
    return f16_mul(num, f16_inv(den))


def f16_fro8(a):
    for _ in range(8):
        a = f16_fro(a)
    return a


def final_exp_fast(f):
    g = f16_mul(f16_fro8(f), f16_inv(f))   # f^(p^8-1)
    return f16_pow(g, HARD)


def rand_pt16():
    while True:
        x = [random.randrange(P) for _ in range(16)]
        rhs = f16_add(f16_mul(f16_mul(x, x), x), f16_mul(A16, x))
        # sqrt in Fp16: try z^((p^16+? )) -- use generic: a^((N+? )) -- slow.
        # Instead: pick x in the Fp2-subfield? Simpler: use x = w^i scaled.
        # Try Tonelli in Fp16 via exponent (N16+1)/2? N16 = p^16-1, p^16-1 = 2^s * q.
        N = P ** 16 - 1
        q, s = N, 0
        while q % 2 == 0:
            q //= 2
            s += 1
        # find non-residue
        z = None
        for _ in range(50):
            cand = [random.randrange(P) for _ in range(16)]
            if f16_pow(cand, q) != f16_one() and \
               f16_pow(cand, N // 2) == f16_sub(f16_one(), f16_one()) or True:
                if f16_pow(cand, N // 2) != f16_one():
                    z = cand
                    break
        if z is None:
            continue
        if f16_pow(rhs, N // 2) != f16_one():
            continue  # not a residue
        m, c, tt, rr = s, f16_pow(z, q), f16_pow(rhs, q), f16_pow(rhs, (q + 1) // 2)
        one = f16_one()
        while not f16_eq(tt, one):
            i, t2 = 0, tt
            while not f16_eq(t2, one):
                t2 = f16_mul(t2, t2)
                i += 1
                if i >= m:
                    break
            if i >= m:
                break
            b = f16_pow(c, 1 << (m - i - 1))
            m = i
            c = f16_mul(b, b)
            tt = f16_mul(f16_mul(tt, b), b)
            rr = f16_mul(rr, b)
        if f16_eq(f16_mul(rr, rr), rhs):
            return (x, rr)


def main():
    print("building G2 = ker(pi - [p]) projection ...")
    h = (P ** 16 - 1) // R
    for attempt in range(20):
        Rpt = rand_pt16()
        Tpt = ec16_mul(Rpt, h)
        if Tpt is None:
            continue
        if ec16_mul(Tpt, R) is not None:
            continue
        Q = ec16_add(ec16_fro(Tpt), ec16_mul(Tpt, R - BETA))
        if Q is None:
            continue
        if ec16_mul(Q, R) is not None:
            continue
        piQ = ec16_fro(Q)
        pQ = ec16_mul(Q, P)
        if f16_eq(piQ[0], pQ[0]) and f16_eq(piQ[1], pQ[1]):
            print("found ker(pi-[p]) point after %d attempts" % (attempt + 1))
            G2 = Q
            break
    else:
        print("FAILED to construct G2")
        return

    G1 = find_g1()
    print("G1.x = 0x%x" % G1[0])
    print("G1.y = 0x%x" % G1[1])
    print("G2.x coeffs:", [i for i in range(16) if G2[0][i]])
    print("G2.y coeffs:", [i for i in range(16) if G2[1][i]])

    P16 = (lift_fp(G1[0]), lift_fp(G1[1]))

    def ate(Pfp16, Q):
        return final_exp_fast(miller_fast(Pfp16, Q, T - 1))

    def tate(Pfp16, Q):
        return final_exp_fast(miller_fast(Q, Pfp16, R))

    e = ate(P16, G2)
    print("ate e(G1,G2) != 1:", not f16_is_one(e))
    print("ate e^r == 1:", f16_is_one(f16_pow(e, R)))

    a, b = 7, 13
    print("ate e(aP,Q)  == e^a  :", f16_eq(ate(ec16_mul(P16, a), G2), f16_pow(e, a)))
    print("ate e(P,bQ)  == e^b  :", f16_eq(ate(P16, ec16_mul(G2, b)), f16_pow(e, b)))
    print("ate e(aP,bQ) == e^ab :",
          f16_eq(ate(ec16_mul(P16, a), ec16_mul(G2, b)), f16_pow(e, a * b)))
    P2 = ec16_mul(P16, 5)
    e_sum = ate(ec16_add(P16, P2), G2)
    print("ate e(P1+P2,Q) == e(P1,Q)e(P2,Q):",
          f16_eq(e_sum, f16_mul(e, ate(P2, G2))))

    et = tate(P16, G2)
    print("tate e(G1,G2) != 1:", not f16_is_one(et))
    print("tate e^r == 1:", f16_is_one(f16_pow(et, R)))
    print("tate e(2P,Q) == e^2:",
          f16_eq(tate(ec16_mul(P16, 2), G2), f16_pow(et, 2)))

    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "kss16_kat.txt")
    with open(out, "w") as fh:
        fh.write("# KSS16 ate e(G1,G2), Fp16=Fp[w]/(w^16-2)\n")
        fh.write("# G1.x=0x%x\n# G1.y=0x%x\n" % G1)
        for i in range(16):
            fh.write("c[%d]=0x%085x\n" % (i, e[i]))
    print("== KAT e(G1,G2) ==")
    for i in range(16):
        print("c[%2d] = 0x%085x" % (i, e[i]))


if __name__ == "__main__":
    main()
