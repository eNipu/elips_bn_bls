#!/usr/bin/env python3
"""Fast KSS16 oracle: finds G1, G2 (on the correct quartic twist), computes the
ate pairing e(G1,G2) in Fp16 = Fp[w]/(w^16-2), checks bilinearity, cross-checks
against the Tate pairing, and emits a KAT file.

Run:  python3 tools/reference/kss16_oracle.py
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kss16_ref import (X, T, R, P, A, DELTA, is_prime, sqrt_mod,
                       f16, f16_mul, f16_add, f16_sub, f16_neg, f16_scalar,
                       f16_one, f16_is_one, f16_is_zero, f16_eq, f16_fro,
                       f16_pow, f16_inv, f2, f2_add, f2_sub, f2_mul, f2_inv,
                       f2_eq, f2_is_zero, f2_sqrt, lift_fp, lift_fp2,
                       ec_add, ec_mul, ec2_add, ec2_mul, ec16_add, ec16_mul,
                       ec16_fro, find_g1, _FRO_G, _PMOD)

random.seed(20261130)

# ---------------------------------------------------------------------------
# optimized Miller: keep numerator/denominator separate, one inversion at end
# ---------------------------------------------------------------------------
C3 = lift_fp(3)
A16 = lift_fp(A)


def miller_fast(Ppt, Qpt, m):
    """f_{m,Q}(P): Q moving, evaluated at P. Returns num/den (batch-inverted)."""
    num = f16_one()
    den = f16_one()
    Rpt = Qpt
    for b in bin(m)[3:]:
        xR, yR = Rpt
        # doubling step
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


EASY = P ** 8 - 1
HARD = (P ** 8 + 1) // R
assert EASY * HARD == (P ** 16 - 1) // R


def final_exp_fast(f):
    # easy part: f^(p^8 - 1) = f^(p^8) * f^-1 = fro8(f) * inv(f)
    g = f16_mul(f16_fro8(f), f16_inv(f))
    # hard part
    return f16_pow(g, HARD)


U_W8 = (0, 1)               # u in Fp2 = (0,1) with u^2 = 2


def ate_pairing(Pfp, Q2, d=U_W8):
    P16 = (lift_fp(Pfp[0]), lift_fp(Pfp[1]))
    Q16 = psi_twist(Q2, d)
    f = miller_fast(P16, Q16, T - 1)
    return final_exp_fast(f)


def tate_pairing(Pfp, Q2, d=U_W8):
    P16 = (lift_fp(Pfp[0]), lift_fp(Pfp[1]))
    Q16 = psi_twist(Q2, d)
    f = miller_fast(Q16, P16, R)   # f_{r,P}(Q)
    return final_exp_fast(f)


# ---------------------------------------------------------------------------
# twist handling: E_d/Fp2: y^2 = x^3 + d x ; iso to E/Fp16 via s^4 = 1/d
# for d = u = w^8 we may take s = w^2 (s^4 = w^8 = u): psi(x,y) = (x w^-4, y w^-6)
# ---------------------------------------------------------------------------
_W = [0] * 16
_W[1] = 1
_WINV = f16_inv(_W)
PSI_X = f16_pow(_WINV, 4)   # w^-4
PSI_Y = f16_pow(_WINV, 6)   # w^-6


def psi_twist(pt, d):
    """psi_d: E_d(Fp2) -> E(Fp16), (x,y) -> (s^-2 x, s^-3 y) with s^4 = 1/d.
    Specialized for d = u (s = w^2)."""
    x, y = pt
    return (f16_mul(lift_fp2(x), PSI_X), f16_mul(lift_fp2(y), PSI_Y))


# ec2 over a general twist E_d: y^2 = x^3 + d x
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


def f2_sqrt_fast(z):
    return f2_sqrt(z)


def isqrt(n):
    return sqrt_mod(n, P) if False else __import__("math").isqrt(n)


def main():
    print("== KSS16 params ==")
    print("x = 0x%x (%d bits)" % (X, X.bit_length()))
    print("t = 0x%x (%d bits)" % (T, T.bit_length()))
    print("r = 0x%x (%d bits) prime=%s" % (R, R.bit_length(), is_prime(R)))
    print("p = 0x%x (%d bits) prime=%s" % (P, P.bit_length(), is_prime(P)))
    assert (P + 1 - T) % R == 0
    for j in range(1, 16):
        assert pow(P, j, R) != 1
    assert pow(P, 16, R) == 1 and pow(P, 8, R) == R - 1
    print("k = 16 exactly; r | p^8+1; h1 = %d bits"
          % ((P + 1 - T) // R).bit_length())

    # --- quartic twist traces over Fp2: {±t2, ±t*s}, t2 = t^2-2p, s^2=4p-t^2
    t2 = T * T - 2 * P
    assert T % 2 == 0
    c0 = T // 2
    d0sq = P - c0 * c0
    d0 = isqrt(d0sq)
    assert d0 * d0 == d0sq
    s = 2 * d0
    assert (4 * P - T * T) == s * s
    cands = [t2, -t2, T * s, -T * s]
    print("twist trace candidates mod r:")
    good = []
    for c in cands:
        ok = (P * P + 1 - c) % R == 0
        print("  c = %s : r | p^2+1-c ? %s   c mod r = 0x%x"
              % ("t2" if c == t2 else "-t2" if c == -t2 else
                 "ts" if c == T * s else "-ts", ok, c % R))
        if ok:
            good.append(c)
    print("2p mod r = 0x%x ; t-p mod r = 0x%x" % (2 * P % R, (T - P) % R))
    for c in good:
        print("  candidate c mod r = 0x%x" % (c % R))

    # --- find d in Fp2*/(Fp2*)^4 whose twist has an r-torsion point, and the
    #     right eigenvalue: psi(Q) must satisfy pi(psi(Q)) = [p] psi(Q).
    N2 = P * P - 1
    # generator of Fp2*/(Fp2*)^4 (order 4 since 16 | p^2-1)
    g = None
    def f2pow(b, ex):
        r = (1, 0)
        while ex:
            if ex & 1:
                r = f2_mul(r, b)
            b = f2_mul(b, b)
            ex >>= 1
        return r
    for _ in range(100):
        cand = (random.randrange(1, P), random.randrange(0, P))
        if f2pow(cand, N2 // 4) != (1, 0):
            g = cand
            break
    assert g is not None
    reps = [f2pow(g, i) for i in range(4)]  # 1, g, g^2, g^3
    print("quartic twist reps:", ["(0x%x,0x%x)" % r for r in reps])

    G2 = None
    used_d = None
    used_c = None
    for d in reps:
        add, mul = make_ec2(d)
        for c in good:
            h = (P * P + 1 - c) // R
            tries = 0
            for _ in range(60):
                xc = (random.randrange(1, P), random.randrange(0, P))
                rhs = f2_add(f2_mul(f2_mul(xc, xc), xc), f2_mul(d, xc))
                y = f2_sqrt_fast(rhs)
                if y is None:
                    continue
                tries += 1
                S = mul((xc, y), h)
                if S is None:
                    continue
                if mul(S, R) is None:
                    # candidate r-torsion; check eigenvalue via psi
                    Q16 = psi_twist(S, d)
                    # for d != u the psi is different; only d=u has psi_twist.
                    # We'll verify the eigenvalue with a generic psi below.
                    G2 = S
                    used_d = d
                    used_c = c
                    break
            if G2 is not None:
                break
        if G2 is not None:
            break
    if G2 is None:
        print("no G2 found on quartic twists; good =", good)
        return
    print("found r-torsion on twist d = (0x%x, 0x%x), trace cand c mod r = 0x%x"
          % (used_d[0], used_d[1], used_c % R))

    # generic psi for arbitrary d: s^4 = 1/d in Fp16
    N16 = P ** 16 - 1
    t = N16
    while t % 4 == 0:
        t //= 4
    m4 = pow(4, -1, t)

    def psi_general(pt, d):
        dinv = f2_inv(d)
        a = lift_fp2(dinv)
        s = f16_pow(a, m4)          # s^4 = 1/d
        assert f16_eq(f16_pow(s, 4), a), "d is not a 4th power"
        s2 = f16_mul(s, s)
        s3 = f16_mul(s2, s)
        s2i = f16_inv(s2)
        s3i = f16_inv(s3)
        x, y = pt
        return (f16_mul(lift_fp2(x), s2i), f16_mul(lift_fp2(y), s3i))

    Q16 = psi_general(G2, used_d)
    assert ec16_mul(Q16, R) is None, "psi(G2) not order r"
    piQ = ec16_fro(Q16)
    pQ = ec16_mul(Q16, P)
    eig_ok = f16_eq(piQ[0], pQ[0]) and f16_eq(piQ[1], pQ[1])
    print("pi(psi(G2)) == [p] psi(G2) :", eig_ok)
    if not eig_ok:
        # try the other eigenvalue projection: Q' = pi(S) - [beta] S, beta = t-p
        beta = (T - P) % R
        S16 = psi_general(G2, used_d)
        Qp = ec16_add(ec16_fro(S16), ec16_mul(S16, R - beta))
        if Qp is not None and ec16_mul(Qp, R) is None:
            Q16 = Qp
            piQ = ec16_fro(Q16)
            pQ = ec16_mul(Q16, P)
            eig_ok = f16_eq(piQ[0], pQ[0]) and f16_eq(piQ[1], pQ[1])
            print("after projection onto ker(pi-[p]):", eig_ok)

    # check whether Q16 lies in the sparse psi image for d = u
    # (x coeffs only at 4,12; y only at 2,10)
    def sparse(pt):
        x, y = pt
        xs = {4, 12}
        ys = {2, 10}
        return all(x[i] == 0 for i in range(16) if i not in xs) and \
               all(y[i] == 0 for i in range(16) if i not in ys)
    print("psi(G2) sparse (in u-twist image):", sparse(Q16))

    G1 = find_g1()
    print("G1.x = 0x%x" % G1[0])
    print("G1.y = 0x%x" % G1[1])
    print("G2'.x = (0x%x, 0x%x)" % G2[0])
    print("G2'.y = (0x%x, 0x%x)" % G2[1])
    print("d     = (0x%x, 0x%x)" % used_d)

    # --- pairings ---
    # use psi_general for the pairing so the oracle matches whatever d we found
    def ate(Pfp, Q2):
        P16 = (lift_fp(Pfp[0]), lift_fp(Pfp[1]))
        Q16 = psi_general(Q2, used_d)
        f = miller_fast(P16, Q16, T - 1)
        return final_exp_fast(f)

    def tate(Pfp, Q2):
        P16 = (lift_fp(Pfp[0]), lift_fp(Pfp[1]))
        Q16 = psi_general(Q2, used_d)
        f = miller_fast(Q16, P16, R)
        return final_exp_fast(f)

    add2, mul2 = make_ec2(used_d)
    print("== ate pairing ==")
    e = ate(G1, G2)
    print("e(G1,G2) != 1:", not f16_is_one(e))
    print("e^r == 1:", f16_is_one(f16_pow(e, R)))

    a, b = 7, 13
    e_a = ate(ec_mul(G1, a), G2)
    e_b = ate(G1, mul2(G2, b))
    e_ab = ate(ec_mul(G1, a), mul2(G2, b))
    P2 = ec_mul(G1, 5)
    e_sum = ate(ec_add(G1, P2), G2)
    print("ate e(aP,Q)  == e(P,Q)^a  :", f16_eq(e_a, f16_pow(e, a)))
    print("ate e(P,bQ)  == e(P,Q)^b  :", f16_eq(e_b, f16_pow(e, b)))
    print("ate e(aP,bQ) == e(P,Q)^ab :", f16_eq(e_ab, f16_pow(e, a * b)))
    print("ate e(P1+P2,Q)== e(P1,Q)e(P2,Q):",
          f16_eq(e_sum, f16_mul(e, ate(P2, G2))))

    print("== tate cross-check ==")
    et = tate(G1, G2)
    print("tate e(G1,G2) != 1:", not f16_is_one(et))
    print("tate e^r == 1:", f16_is_one(f16_pow(et, R)))
    print("tate e(2P,Q) == e(P,Q)^2:",
          f16_eq(tate(ec_mul(G1, 2), G2), f16_pow(et, 2)))
    print("ate/tate relation e_ate == e_tate^(?) -- both in mu_r, compare logs"
          " numerically via random exponent:")
    k = 12345
    print("  ate  e(kP,Q) == e^k :", f16_eq(ate(ec_mul(G1, k), G2), f16_pow(e, k)))
    print("  tate e(kP,Q) == e^k :", f16_eq(tate(ec_mul(G1, k), G2), f16_pow(et, k)))

    out = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "kss16_kat.txt")
    with open(out, "w") as fh:
        fh.write("# KSS16 ate pairing e(G1,G2), Fp16 = Fp[w]/(w^16-2), coeffs w^0..w^15\n")
        fh.write("# G1.x = 0x%x\n# G1.y = 0x%x\n" % G1)
        fh.write("# G2'.x = (0x%x, 0x%x)\n# G2'.y = (0x%x, 0x%x)\n" % (G2[0] + G2[1]))
        fh.write("# d = (0x%x, 0x%x)\n" % used_d)
        for i in range(16):
            fh.write("0x%085x\n" % e[i])
    print("wrote", out)
    print("== KAT ==")
    for i in range(16):
        print("c[%2d] = 0x%085x" % (i, e[i]))


if __name__ == "__main__":
    main()
