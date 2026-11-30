#!/usr/bin/env python3
"""KSS16 oracle v4 -- mirrors the eNipu/pairingma128 KSS16 reference exactly.

Tower (same as reference): Fp2 = Fp[u]/(u^2-2) via basis mul c1=2;
Fp4 = Fp2[v]/(v^2-u) (mul_v = mul_i then basis); Fp8 = Fp4[s]/(s^2-v);
Fp16 = Fp8[t]/(t^2-s). Layout index: Fp16.x{x0,x1} -> Fp8 -> Fp4{x0,x1}
-> Fp2{x0,x1} -> Fp{x0}. So flat index = ((x1?8:0)+(x1?4:0)+(x1?2:0)+(x1?1:0))
with outermost first. We use flat list c[0..15] with
c[i] = coeff of w^i where w = t, i.e. w^16 = 2 (since t^2=s, s^2=v, v^2=u,
u^2=2 => w^16 = 2). Good: matches our Fp[w]/(w^16-2) with w^i = c[i].

Curve: E: y^2 = x^3 + a_x x over Fp (a_x found by search = 1 for our x);
G2 given directly as EFp16 point (reference test uses Q_Fp16 with hardcoded
coords) -- the reference embeds G2 as an Fp16 point whose x lives in the
Fp4 slice x.x0.x1 (i.e. coeffs w^4..w^7) and y in y.x1.x1 (coeffs w^12..w^15).

Pairing: ate over loop t-1 with Miller_algo(ANS, G2, G1, t-1) then
Final_Exp = (f^(p^8))/f  [easy]  then  hard = ^((p^8+1)/r).
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kss16_ref import (X, T, R, P, is_prime, sqrt_mod, f16_is_zero,
                       f16, f16_mul, f16_add, f16_sub, f16_one, f16_is_one,
                       f16_eq, f16_fro, f16_pow, f16_inv, lift_fp,
                       ec_add, ec_mul, find_g1)

random.seed(99)

# reference hardcoded G1 (from pairingma128 test.c)
G1X = 585634432000126707887057629201458798521445673169852167601690963969803976546284829414253996667593644070
G1Y = 354142610799165644039571248952651466071208533406755516950532183093299777682028181848353083070437124285
# note: test.c y string looks typo'd; we use find_g1() instead and verify order.

# reference hardcoded G2 as Fp16 coeffs (x: x0.x1.x0.x0.. = w^4..w^7 ;
# y: x1.x1.x0.x0.. = w^12..w^15)
G2X = [0]*16
G2Y = [0]*16
_x1 = [244491741495785299367612042330502507448971522000836606635913541960426621971155507113603357863094662406,
       218139782565182912336439776658495825407576298090161716969444130503315739115994708740875588793005720529,
       489284606975189850057489668560782153703917092806842888347849447445917065112045634272024913067442383327,
       246161136867400494929650830056723287620786052741538082500453356439354042813046547782023695596667138627]
_y1 = [48629828925217256502074899893821067838880538260652902679139733711894991914937403050096788961116072841,
       338343177397929794197126001730091007944155731601968256694856657191699538746843500939799293603025576582,
       38952231663050097715674495759233974069804273632029475897530255418880509349197207272848037446206236227,
       250604271284793810746824678011335939079727656816914850518650242212895946469531880085329357599729742073]
for i in range(4):
    G2X[4 + i] = _x1[i] % P
    G2Y[12 + i] = _y1[i] % P

A16 = lift_fp(1)          # a_x = 1
C3 = lift_fp(3)


def ec16_add(Pt, Qt):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if f16_eq(x1, x2) and f16_is_zero(f16_add(y1, y2)):
        return None
    if f16_eq(x1, x2) and f16_eq(y1, y2):
        lam = f16_mul(f16_add(f16_mul(C3, f16_mul(x1, x1)), A16),
                      f16_inv(f16_add(y1, y1)))
    else:
        lam = f16_mul(f16_sub(y2, y1), f16_inv(f16_sub(x2, x1)))
    x3 = f16_sub(f16_sub(f16_mul(lam, lam), x1), x2)
    y3 = f16_sub(f16_mul(lam, f16_sub(x1, x3)), y1)
    return (x3, y3)


def ec16_mul(Pt, k):
    Rr = None
    Q = Pt
    while k:
        if k & 1:
            Rr = ec16_add(Rr, Q)
        Q = ec16_add(Q, Q)
        k >>= 1
    return Rr


def miller(Ppt, Qpt, m):
    """Miller_algo(ANS, Q, P, m): f_{m,Q}(P), Q moving, evaluated at P."""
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
        f = f16_mul(f16_mul(f, f), f16_div(l, v))
        Rpt = (x2, y2)
        if b == '1':
            xR, yR = Rpt
            xQ, yQ = Qpt
            lam = f16_mul(f16_sub(yQ, yR), f16_inv(f16_sub(xQ, xR)))
            x3 = f16_sub(f16_sub(f16_mul(lam, lam), xR), xQ)
            y3 = f16_sub(f16_mul(lam, f16_sub(xR, x3)), yR)
            l = f16_sub(f16_sub(Ppt[1], yR), f16_mul(lam, f16_sub(Ppt[0], xR)))
            v = f16_sub(Ppt[0], x3)
            f = f16_mul(f, f16_div(l, v))
            Rpt = (x3, y3)
    return f


def f16_div(a, b):
    return f16_mul(a, f16_inv(b))


def f16_fro8(a):
    for _ in range(8):
        a = f16_fro(a)
    return a


HARD = (P ** 8 + 1) // R


def final_exp(f):
    g = f16_mul(f16_fro8(f), f16_inv(f))   # f^(p^8-1)
    return f16_pow(g, HARD)


def ate(P16, Q16):
    return final_exp(miller(P16, Q16, T - 1))


def tate(P16, Q16):
    return final_exp(miller(Q16, P16, R))


def main():
    print("== params ==")
    print("p prime:", is_prime(P), " r prime:", is_prime(R))
    assert (P + 1 - T) % R == 0

    G1 = find_g1()
    print("G1 (searched): 0x%x 0x%x" % G1)
    # also check the reference's hardcoded G1 is on the curve and order r
    P_ref = (G1X % P, G1Y % P)
    rhs = (pow(G1X % P, 3, P) + (G1X % P)) % P
    print("ref G1 on curve:", (G1Y * G1Y - rhs) % P == 0)
    if (G1Y * G1Y - rhs) % P == 0:
        print("ref G1 order r:", ec_mul(P_ref, R) is None)

    G2 = (list(G2X), list(G2Y))
    rhs2 = f16_add(f16_mul(f16_mul(G2[0], G2[0]), G2[0]), f16_mul(A16, G2[0]))
    print("ref G2 on E(Fp16):", f16_eq(f16_mul(G2[1], G2[1]), rhs2))
    G2ord = ec16_mul(G2, R)
    print("ref G2 order r:", G2ord is None)
    if G2ord is not None:
        print("ref G2 NOT order r -- cofactor multiply needed")
        # multiply by (p^16-1)/r cofactor? that gives order dividing r only if...
        # try (p^16-1)/r is the full cofactor of E(Fp16) wrt r? #E(Fp16) = ?
        # just try h = (p^16-1)//R
        h = (P ** 16 - 1) // R
        G2c = ec16_mul(G2, h)
        print("  after cofactor h: order r?", G2c is not None and ec16_mul(G2c, R) is None)

    # Frobenius eigenvalue check on ref G2
    from kss16_ref import ec16_fro
    piQ = ec16_fro(G2)
    pQ = ec16_mul(G2, P)
    print("pi(refG2) == [p]refG2:",
          piQ is not None and pQ is not None and
          f16_eq(piQ[0], pQ[0]) and f16_eq(piQ[1], pQ[1]))

    P16 = (lift_fp(G1[0]), lift_fp(G1[1]))
    print("== ate pairing (searched G1, ref G2) ==")
    e = ate(P16, G2)
    print("e != 1:", not f16_is_one(e))
    print("e^r == 1:", f16_is_one(f16_pow(e, R)))

    a, b = 31, 11   # same as reference test
    e_a = ate(ec16_mul(P16, a), G2)
    e_b = ate(P16, ec16_mul(G2, b))
    e_ab = ate(ec16_mul(P16, a), ec16_mul(G2, b))
    print("ate e(aP,Q) == e^a :", f16_eq(e_a, f16_pow(e, a)))
    print("ate e(P,bQ) == e^b :", f16_eq(e_b, f16_pow(e, b)))
    print("ate e(aP,bQ)== e^ab:", f16_eq(e_ab, f16_pow(e, a * b)))

    print("== tate cross-check ==")
    et = tate(P16, G2)
    print("tate e != 1:", not f16_is_one(et))
    print("tate e^r == 1:", f16_is_one(f16_pow(et, R)))
    print("tate e(2P,Q) == e^2:", f16_eq(tate(ec16_mul(P16, 2), G2), f16_pow(et, 2)))

    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "kss16_kat.txt")
    with open(out, "w") as fh:
        fh.write("# KSS16 ate e(G1,G2) Fp16=Fp[w]/(w^16-2) coeffs w^0..w^15\n")
        fh.write("# G1.x = 0x%x\n# G1.y = 0x%x\n" % G1)
        fh.write("# G2 coeffs:\n")
        for i in range(16):
            fh.write("gx[%d]=0x%085x\n" % (i, G2[0][i]))
        for i in range(16):
            fh.write("gy[%d]=0x%085x\n" % (i, G2[1][i]))
        for i in range(16):
            fh.write("c[%d]=0x%085x\n" % (i, e[i]))
    print("== KAT ==")
    for i in range(16):
        print("c[%2d] = 0x%085x" % (i, e[i]))


if __name__ == "__main__":
    main()
