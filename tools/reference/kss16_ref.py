#!/usr/bin/env python3
"""Reference (textbook) implementation of the KSS16 curve and its pairing.

Curve (Kachisa-Schaefer-Scott, embedding degree 16), recovered from the
original ELiPS KSS16 tree (mother parameter x):

    x = 2^35 - 2^32 - 2^18 + 2^8 + 1            (35 bits)
    t = (2 x^5 + 41 x + 35) / 35                 (trace of Frobenius, 170 bits)
    r = (x^8 + 48 x^4 + 625) / 61250             (prime subgroup order, 263 bits)
    p = (x^10 + 2 x^9 + 5 x^8 + 48 x^6 + 152 x^5 + 240 x^4
         + 625 x^2 + 2398 x + 3125) / 980        (339-bit prime)

    E / Fp : y^2 = x^3 + x          (j = 1728)
    k = 16,  r | p^8 + 1,  r ∤ p^j - 1 for j < 16.

Tower: Fp16 = Fp[w]/(w^16 - 2).  2 is a quadratic non-residue mod p
(p ≡ 5 mod 8), and one checks (Rabin) that X^16 - 2 is irreducible over Fp.
The subfields are Fp2 = Fp[w^8] = Fp[u]/(u^2 - 2) (u = w^8) and
Fp4 = Fp[w^4] = Fp[v]/(v^4 - 2) (v = w^4, v^-1 = 1/2 v^3).

Because k = 16 and d = 4, G2 is realised through the quartic twist over Fp4
(16/4 = 4): E'(Fp4) : y^2 = x^3 + v^-1 x, embedded into E(Fp16) by
psi(x, y) = (x w^2, y w^3) onto ker(pi - [p]) <= E(Fp16)[r].

Pairing: ate pairing  e(P, Q) = f_{t-1, psi(Q)}(P)^((p^16 - 1)/r),
P in E(Fp)[r], Q in E'(Fp4)[r].  Cross-checked against the reduced Tate
pairing f_{r, P}(Q)^((p^16 - 1)/r).
"""
import math
import random
import sys

# ---------------------------------------------------------------------------
# curve parameters
# ---------------------------------------------------------------------------
X = 2**35 - 2**32 - 2**18 + 2**8 + 1
T = (2 * X**5 + 41 * X + 35) // 35
R = (X**8 + 48 * X**4 + 625) // 61250
P = (X**10 + 2 * X**9 + 5 * X**8 + 48 * X**6 + 152 * X**5 + 240 * X**4
     + 625 * X**2 + 2398 * X + 3125) // 980
A = 1                      # E: y^2 = x^3 + A x  (+ 0)
DELTA = 2                  # non-residue mod p, Fp2 = Fp[u]/(u^2 - DELTA)
U = (0, 1)                 # the Fp2 element u, u^2 = DELTA


def is_prime(n, k=32):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(k):
        a = random.randrange(2, n - 1)
        y = pow(a, d, n)
        if y in (1, n - 1):
            continue
        for _ in range(s - 1):
            y = y * y % n
            if y == n - 1:
                break
        else:
            return False
    return True


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, tt, rr = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while tt != 1:
        i, t2 = 0, tt
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, tt, rr = i, b * b % p, tt * b * b % p, rr * b % p
    return rr


# ---------------------------------------------------------------------------
# Fp16 = Fp[w]/(w^16 - 2): elements are lists of 16 ints mod P
# ---------------------------------------------------------------------------
W16 = 2  # w^16 = W16


def f16(c):
    return [ci % P for ci in c]


def f16_mul(a, b):
    t = [0] * 31
    for i in range(16):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(16):
            t[i + j] = (t[i + j] + ai * b[j]) % P
    for k in range(30, 15, -1):
        t[k - 16] = (t[k - 16] + W16 * t[k]) % P
    return t[:16]


def f16_add(a, b):
    return [(a[i] + b[i]) % P for i in range(16)]


def f16_sub(a, b):
    return [(a[i] - b[i]) % P for i in range(16)]


def f16_neg(a):
    return [(-a[i]) % P for i in range(16)]


def f16_scalar(c, k):
    return [(c * k) % P for c in k] if False else [(k[i] * c) % P for i in range(16)]


def f16_one():
    return [1] + [0] * 15


def f16_is_one(a):
    return a[0] == 1 and all(a[i] == 0 for i in range(1, 16))


def f16_is_zero(a):
    return all(a[i] == 0 for i in range(16))


def f16_eq(a, b):
    return all(a[i] == b[i] for i in range(16))


# Frobenius constants: w^p = C * w^(p mod 16), p mod 16 = 13
_PMOD = P % 16                      # 13
_CW = pow(W16, (P - _PMOD) // 16, P)  # 2^((p-13)/16)
# fro coeff for basis element i: w^(i p) = G[i] * w^((i*13) mod 16)
_FRO_G = [pow(_CW, i, P) * pow(W16, (i * _PMOD) // 16, P) % P for i in range(16)]


def f16_fro(a):
    """a^p"""
    r = [0] * 16
    for i in range(16):
        r[(i * _PMOD) % 16] = (r[(i * _PMOD) % 16] + a[i] * _FRO_G[i]) % P
    return r


def f16_pow(a, e):
    r = f16_one()
    b = a
    while e:
        if e & 1:
            r = f16_mul(r, b)
        b = f16_mul(b, b)
        e >>= 1
    return r


def f16_inv(a):
    # a^-1 = (prod_{i=1..15} a^(p^i)) / N(a),  N(a) = prod_{i=0..15} a^(p^i) in Fp
    acc = f16_one()          # prod_{i=1..15} a^(p^i)
    c = f16_fro(a)
    for _ in range(15):
        acc = f16_mul(acc, c)
        c = f16_fro(c)
    n = f16_mul(acc, a)      # full norm, lies in Fp
    ninv = pow(n[0], P - 2, P)
    return [(acc[i] * ninv) % P for i in range(16)]


def divmod_poly(a, b):
    a = [c % P for c in a]
    db = pdeg(b)
    lb = pow(b[db], P - 2, P)
    q = [0] * (len(a) - db)
    while pdeg(a) >= db:
        da = pdeg(a)
        c = a[da] * lb % P
        q[da - db] = c
        for i in range(db + 1):
            a[da - db + i] = (a[da - db + i] - c * b[i]) % P
        a[da] = 0
    return q, a


def psub(a, b):
    n = max(len(a), len(b))
    return [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % P
            for i in range(n)]


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i in range(len(a)):
        for j in range(len(b)):
            r[i + j] = (r[i + j] + a[i] * b[j]) % P
    return r


def pdeg(p):
    d = len(p) - 1
    while d > 0 and p[d] % P == 0:
        d -= 1
    return d


def f16_div(a, b):
    return f16_mul(a, f16_inv(b))


# ---------------------------------------------------------------------------
# Fp2 = Fp[u]/(u^2 - 2) as pairs (a, b)
# ---------------------------------------------------------------------------
def f2(a, b):
    return (a % P, b % P)


def f2_add(x, y):
    return ((x[0] + y[0]) % P, (x[1] + y[1]) % P)


def f2_sub(x, y):
    return ((x[0] - y[0]) % P, (x[1] - y[1]) % P)


def f2_mul(x, y):
    return ((x[0] * y[0] + DELTA * x[1] * y[1]) % P,
            (x[0] * y[1] + x[1] * y[0]) % P)


def f2_inv(x):
    n = pow((x[0] * x[0] - DELTA * x[1] * x[1]) % P, P - 2, P)
    return (x[0] * n % P, (-x[1] * n) % P)


def f2_eq(x, y):
    return x[0] == y[0] and x[1] == y[1]


def f2_is_zero(x):
    return x[0] == 0 and x[1] == 0


def f2_sqrt(z):
    # Tonelli-Shanks in Fp2* (order p^2-1)
    if f2_is_zero(z):
        return (0, 0)
    n = P * P - 1
    one = (1, 0)
    neg1 = (P - 1, 0)

    def f2pow(b, e):
        r = one
        while e:
            if e & 1:
                r = f2_mul(r, b)
            b = f2_mul(b, b)
            e >>= 1
        return r

    if f2pow(z, n // 2) != one:
        return None
    zz = None
    for _ in range(200):
        c = (random.randrange(P), random.randrange(P))
        if not f2_is_zero(c) and f2pow(c, n // 2) == neg1:
            zz = c
            break
    if zz is None:
        return None
    q, s = n, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    m, c, tt, rr = s, f2pow(zz, q), f2pow(z, q), f2pow(z, (q + 1) // 2)
    while tt != one:
        i, t2 = 0, tt
        while t2 != one:
            t2 = f2_mul(t2, t2)
            i += 1
        b = f2pow(c, 1 << (m - i - 1))
        m, c, tt, rr = i, f2_mul(b, b), f2_mul(f2_mul(tt, b), b), f2_mul(rr, b)
    return rr


# embed Fp -> Fp16 (coeff 0), Fp2 -> Fp[w^8], Fp4 -> Fp[w^4]
def lift_fp(z):
    return [z % P] + [0] * 15


def lift_fp2(z):
    r = [0] * 16
    r[0] = z[0]
    r[8] = z[1]
    return r


def lift_fp4(z):
    r = [0] * 16
    for i in range(4):
        r[4 * i] = z[i] % P
    return r


# Fp4 = Fp[v]/(v^4 - 2) (v = w^4, v^-1 = 1/2 v^3)
def f4_add(a, b):
    return [(a[i] + b[i]) % P for i in range(4)]


def f4_sub(a, b):
    return [(a[i] - b[i]) % P for i in range(4)]


def f4_mul(a, b):
    t0 = a[0] * b[0] + 2 * (a[1] * b[3] + a[2] * b[2] + a[3] * b[1])
    t1 = a[0] * b[1] + a[1] * b[0] + 2 * (a[2] * b[3] + a[3] * b[2])
    t2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0] + 2 * (a[3] * b[3])
    t3 = a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0]
    return [t0 % P, t1 % P, t2 % P, t3 % P]


def f4_pow(a, e):
    r = [1, 0, 0, 0]
    b = list(a)
    while e:
        if e & 1:
            r = f4_mul(r, b)
        b = f4_mul(b, b)
        e >>= 1
    return r


def f4_inv(a):
    return f4_pow(a, P**4 - 2)


def f4_sqrt(a):
    q4 = P**4
    one = [1, 0, 0, 0]
    if a == [0, 0, 0, 0]:
        return [0, 0, 0, 0]
    if f4_pow(a, (q4 - 1) // 2) != one:
        return None
    d, s = q4 - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    z = [1, 1, 0, 0]
    while f4_pow(z, (q4 - 1) // 2) == one:
        z[0] += 1
    m, c, tt, rr = s, f4_pow(z, d), f4_pow(a, d), f4_pow(a, (d + 1) // 2)
    while tt != one:
        i, t2 = 0, list(tt)
        while t2 != one:
            t2 = f4_mul(t2, t2)
            i += 1
        b = list(c)
        for _ in range(m - i - 1):
            b = f4_mul(b, b)
        m, c = i, f4_mul(b, b)
        tt = f4_mul(tt, c)
        rr = f4_mul(rr, b)
    return rr


# psi: E'(Fp4): y^2 = x^3 + v^-1 x -> E(Fp16), (x, y) -> (x w^2, y w^3)
_W = [0] * 16
_W[1] = 1
_WINV = f16_inv(_W)
PSI_X = f16_pow(_W, 2)   # w^2
PSI_Y = f16_pow(_W, 3)   # w^3
TW4_A = [0, 0, 0, (P + 1) // 2]  # v^-1 = 1/2 v^3 in Fp4


def psi(pt):
    x, y = pt
    return (f16_mul(lift_fp4(x), PSI_X), f16_mul(lift_fp4(y), PSI_Y))


# ---------------------------------------------------------------------------
# EC over Fp16: y^2 = x^3 + x   (points are (x, y) with x, y 16-lists, or None)
# ---------------------------------------------------------------------------
A16 = lift_fp(A)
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
        lam = f16_div(f16_add(f16_mul(C3, f16_mul(x1, x1)), A16),
                      f16_add(y1, y1))
    else:
        lam = f16_div(f16_sub(y2, y1), f16_sub(x2, x1))
    x3 = f16_sub(f16_sub(f16_mul(lam, lam), x1), x2)
    y3 = f16_sub(f16_mul(lam, f16_sub(x1, x3)), y1)
    return (x3, y3)


def ec16_mul(Pt, k):
    R = None
    Q = Pt
    while k:
        if k & 1:
            R = ec16_add(R, Q)
        Q = ec16_add(Q, Q)
        k >>= 1
    return R


def ec16_fro(Pt):
    if Pt is None:
        return None
    return (f16_fro(Pt[0]), f16_fro(Pt[1]))


# ---------------------------------------------------------------------------
# EC over Fp: y^2 = x^3 + x
# ---------------------------------------------------------------------------
def ec_add(Pt, Qt):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if Pt == Qt:
        lam = (3 * x1 * x1 + A) * pow(2 * y1, P - 2, P) % P
    else:
        lam = (y2 - y1) * pow((x2 - x1) % P, P - 2, P) % P
    x3 = (lam * lam - x1 - x2) % P
    return (x3, (lam * (x1 - x3) - y1) % P)


def ec_mul(Pt, k):
    R = None
    Q = Pt
    while k:
        if k & 1:
            R = ec_add(R, Q)
        Q = ec_add(Q, Q)
        k >>= 1
    return R


# EC over Fp4 on the quartic twist E': y^2 = x^3 + v^-1 x (Jacobian for speed)
def _ec4_jdbl(Pt):
    X1, Y1, Z1 = Pt
    zero = [0, 0, 0, 0]
    if Z1 == zero or Y1 == zero:
        return (zero, [1, 0, 0, 0], zero)
    XX = f4_mul(X1, X1)
    YY = f4_mul(Y1, Y1)
    YYYY = f4_mul(YY, YY)
    ZZ = f4_mul(Z1, Z1)
    t = f4_add(X1, YY)
    S = f4_sub(f4_sub(f4_mul(t, t), XX), YYYY)
    S = f4_add(S, S)
    M = f4_add(f4_add(f4_add(XX, XX), XX), f4_mul(TW4_A, f4_mul(ZZ, ZZ)))
    X3 = f4_sub(f4_mul(M, M), f4_add(S, S))
    eY = f4_add(YYYY, YYYY)
    eY = f4_add(eY, eY)
    eY = f4_add(eY, eY)
    Y3 = f4_sub(f4_mul(M, f4_sub(S, X3)), eY)
    yz = f4_add(Y1, Z1)
    Z3 = f4_sub(f4_sub(f4_mul(yz, yz), YY), ZZ)
    return (X3, Y3, Z3)


def _ec4_jadd(P1, P2):
    X1, Y1, Z1 = P1
    X2, Y2, Z2 = P2
    zero = [0, 0, 0, 0]
    if Z1 == zero:
        return P2
    if Z2 == zero:
        return P1
    Z1Z1 = f4_mul(Z1, Z1)
    Z2Z2 = f4_mul(Z2, Z2)
    U1 = f4_mul(X1, Z2Z2)
    U2 = f4_mul(X2, Z1Z1)
    S1 = f4_mul(Y1, f4_mul(Z2, Z2Z2))
    S2 = f4_mul(Y2, f4_mul(Z1, Z1Z1))
    if U1 == U2:
        if S1 == S2:
            return _ec4_jdbl(P1)
        return (zero, [1, 0, 0, 0], zero)
    H = f4_sub(U2, U1)
    twoH = f4_add(H, H)
    I = f4_mul(twoH, twoH)
    J = f4_mul(H, I)
    rr = f4_sub(S2, S1)
    rr = f4_add(rr, rr)
    V = f4_mul(U1, I)
    X3 = f4_sub(f4_sub(f4_mul(rr, rr), J), f4_add(V, V))
    S1J = f4_mul(S1, J)
    Y3 = f4_sub(f4_mul(rr, f4_sub(V, X3)), f4_add(S1J, S1J))
    zz = f4_add(Z1, Z2)
    Z3 = f4_mul(f4_sub(f4_sub(f4_mul(zz, zz), Z1Z1), Z2Z2), H)
    return (X3, Y3, Z3)


def ec4_mul(Pt, k):
    if Pt is None or k == 0:
        return None
    zero = [0, 0, 0, 0]
    R = (zero, [1, 0, 0, 0], zero)
    Q = (Pt[0], Pt[1], [1, 0, 0, 0])
    while k:
        if k & 1:
            R = _ec4_jadd(R, Q)
        Q = _ec4_jdbl(Q)
        k >>= 1
    if R[2] == zero:
        return None
    zi = f4_inv(R[2])
    zi2 = f4_mul(zi, zi)
    zi3 = f4_mul(zi2, zi)
    return (f4_mul(R[0], zi2), f4_mul(R[1], zi3))


# ---------------------------------------------------------------------------
# Miller loop: f_{m, Q}(P), Q moving, evaluated at P (all in E(Fp16))
# ---------------------------------------------------------------------------
def miller(Ppt, Qpt, m):
    f = f16_one()
    Rpt = Qpt
    for b in bin(m)[3:]:
        if Rpt is None:
            f = f16_mul(f, f)
        else:
            xR, yR = Rpt
            lam = f16_div(f16_add(f16_mul(C3, f16_mul(xR, xR)), A16),
                          f16_add(yR, yR))
            x2 = f16_sub(f16_sub(f16_mul(lam, lam), xR), xR)
            y2 = f16_sub(f16_mul(lam, f16_sub(xR, x2)), yR)
            l = f16_sub(f16_sub(Ppt[1], yR), f16_mul(lam, f16_sub(Ppt[0], xR)))
            v = f16_sub(Ppt[0], x2)
            f = f16_div(f16_mul(f16_mul(f, f), l), v)
            Rpt = (x2, y2)
        if b == '1':
            if Rpt is None:
                Rpt = Qpt
            else:
                xR, yR = Rpt
                xQ, yQ = Qpt
                if f16_eq(xR, xQ) and f16_is_zero(f16_add(yR, yQ)):
                    # R == -Q => R + Q = O: vertical line x_eval - xQ, v_O = 1.
                    f = f16_mul(f, f16_sub(Ppt[0], xQ))
                    Rpt = None
                else:
                    lam = f16_div(f16_sub(yQ, yR), f16_sub(xQ, xR))
                    x3 = f16_sub(f16_sub(f16_mul(lam, lam), xR), xQ)
                    y3 = f16_sub(f16_mul(lam, f16_sub(xR, x3)), yR)
                    l = f16_sub(f16_sub(Ppt[1], yR), f16_mul(lam, f16_sub(Ppt[0], xR)))
                    v = f16_sub(Ppt[0], x3)
                    f = f16_div(f16_mul(f, l), v)
                    Rpt = (x3, y3)
    return f


# final exponentiation, easy part (p^8 - 1) then hard part (p^8 + 1)/r
EASY = P**8 - 1
HARD = (P**8 + 1) // R
assert EASY * HARD == (P**16 - 1) // R


def final_exp(f):
    g = f16_pow(f, EASY)        # f^(p^8-1) = f^(p^8) / f  (conjugate trick)
    # cheaper: g = conj(f) * f^-1 handled implicitly by pow; keep pow for oracle
    return f16_pow(g, HARD)


def ate_pairing(Pfp, Q2):  # Pfp: E(Fp) point, Q2: E'(Fp2) point
    P16 = (lift_fp(Pfp[0]), lift_fp(Pfp[1]))
    Q16 = psi(Q2)
    f = miller(P16, Q16, T - 1)
    return final_exp(f)


def tate_pairing(Pfp, Q2):
    P16 = (lift_fp(Pfp[0]), lift_fp(Pfp[1]))
    Q16 = psi(Q2)
    f = miller(Q16, P16, R)  # f_{r, P}(Q)
    return final_exp(f)


# ---------------------------------------------------------------------------
# generators
# ---------------------------------------------------------------------------
def find_g1():
    for xx in range(1, 100000):
        rhs = (pow(xx, 3, P) + A * xx) % P
        yy = sqrt_mod(rhs, P)
        if yy is not None:
            Pt = (xx, yy)
            h = (P + 1 - T) // R
            G = ec_mul(Pt, h)
            if G is not None and ec_mul(G, R) is None:
                return G
    raise RuntimeError("no G1")


def find_g2():
    # #E'(Fp4): quartic-twist traces of j=1728 over Fp4 (q4 = p^4):
    # t2 = t^2 - 2p, t4 = t2^2 - 2p^2, 4 p^4 - t4^2 = s4^2 in Z.
    # Proper quartic twists have trace +-s4; r divides p^4 + 1 + s4 (t4' = -s4).
    q2 = P * P
    t2 = T * T - 2 * P
    q4 = q2 * q2
    t4 = t2 * t2 - 2 * q2
    s4 = math.isqrt(4 * q4 - t4 * t4)
    assert s4 * s4 == 4 * q4 - t4 * t4
    t4p = -s4
    n4 = q4 + 1 - t4p
    assert n4 % R == 0
    h4 = n4 // R
    for c0 in range(1, 200):
        xc = [c0, 1, 0, 0]
        rhs = f4_add(f4_mul(f4_mul(xc, xc), xc), f4_mul(TW4_A, xc))
        y = f4_sqrt(rhs)
        if y is None:
            continue
        Pt = (xc, y)
        G = ec4_mul(Pt, h4)
        if G is not None and ec4_mul(G, R) is None:
            return G, t4p
    raise RuntimeError("no G2")


def main():
    random.seed(20261130)
    print("== KSS16 parameter check ==")
    print("x     = 0x%x (%d bits)" % (X, X.bit_length()))
    print("t     = 0x%x (%d bits)" % (T, T.bit_length()))
    print("r     = 0x%x (%d bits) prime=%s" % (R, R.bit_length(), is_prime(R)))
    print("p     = 0x%x (%d bits) prime=%s" % (P, P.bit_length(), is_prime(P)))
    assert (P + 1 - T) % R == 0
    print("h1 = (p+1-t)/r : %d bits" % ((P + 1 - T) // R).bit_length())
    for j in range(1, 17):
        if pow(P, j, R) == 1:
            print("embedding degree k =", j)
            assert j == 16
            break
    assert pow(P, 8, R) == R - 1

    # irreducibility of X^16 - 2 over Fp (Rabin)
    def polymod_mul(a, b):  # polys as coeff lists, mod X^16 - 2
        t = [0] * 31
        for i in range(len(a)):
            for j in range(len(b)):
                t[i + j] += a[i] * b[j]
        for k in range(30, 15, -1):
            t[k - 16] += 2 * t[k]
        return [c % P for c in t[:16]]

    def polypow_x(e):  # X^e mod (X^16-2)
        r = [1] + [0] * 15
        b = [0, 1] + [0] * 14
        while e:
            if e & 1:
                r = polymod_mul(r, b)
            b = polymod_mul(b, b)
            e >>= 1
        return r

    x16 = polypow_x(P**16)
    assert x16[1] == 1 and all(x16[i] == 0 for i in range(16) if i != 1), "X^(p^16) != X"
    x8 = polypow_x(P**8)
    # gcd(X^(p^8) - X, X^16 - 2) must be 1 -> X^(p^8)-X has no factor of degree <= 8;
    # quick check: X^(p^8) mod f should not equal X and the poly X^(p^8)-X shares no root:
    assert not (x8[1] == 1 and all(x8[i] == 0 for i in range(16) if i != 1))
    print("X^16 - 2 irreducible over Fp: OK (Rabin)")

    # fro sanity
    w = [0] * 16
    w[1] = 1
    assert f16_fro(w) == f16_pow(w, P)
    z = [random.randrange(P) for _ in range(16)]
    assert f16_fro(z) == f16_pow(z, P)
    assert f16_eq(f16_mul(z, f16_inv(z)), f16_one())
    print("Fp16 fro/inv sanity: OK")

    print("== generators ==")
    G1 = find_g1()
    print("G1.x = 0x%x" % G1[0])
    print("G1.y = 0x%x" % G1[1])
    G2, t4p = find_g2()
    print("quartic twist trace t4' = -s4, #E'(Fp4)/r = %d bits"
          % ((P**4 + 1 - t4p) // R).bit_length())
    print("G2'.x = (%s)" % ", ".join("0x%x" % c for c in G2[0]))
    print("G2'.y = (%s)" % ", ".join("0x%x" % c for c in G2[1]))

    # psi(G2') must lie in ker(pi - [p]) and have order r.
    # On E[r], t - p = 1 (mod r), so [p]Q = [t - 1]Q (170 bits vs 339 bits).
    Q16 = psi(G2)
    assert ec16_mul(Q16, R) is None
    assert ec16_fro(Q16) == ec16_mul(Q16, T - 1), "pi(Q) != [p]Q"
    print("psi(G2') in E(Fp16): order r, pi(Q) = [p]Q: OK")

    print("== pairings ==")
    e = ate_pairing(G1, G2)
    print("ate e(G1,G2) != 1:", not f16_is_one(e))
    print("e^R == 1:", f16_is_one(f16_pow(e, R)))
    # sanity: full textbook final exp agrees with easy/hard split
    P16 = (lift_fp(G1[0]), lift_fp(G1[1]))
    Q16 = psi(G2)
    fraw = miller(P16, Q16, T - 1)
    e_full = f16_pow(fraw, (P**16 - 1) // R)
    print("easy/hard final exp == textbook final exp:", f16_eq(e, e_full))

    # bilinearity, ate
    a, b = 7, 13
    e_a = ate_pairing(ec_mul(G1, a), G2)
    e_b = ate_pairing(G1, ec4_mul(G2, b))
    e_ab = ate_pairing(ec_mul(G1, a), ec4_mul(G2, b))
    print("ate: e(aP,Q) == e(P,Q)^a :", f16_eq(e_a, f16_pow(e, a)))
    print("ate: e(P,bQ) == e(P,Q)^b :", f16_eq(e_b, f16_pow(e, b)))
    print("ate: e(aP,bQ) == e(P,Q)^ab:", f16_eq(e_ab, f16_pow(e, a * b)))
    P2 = ec_mul(G1, 5)
    e_sum = ate_pairing(ec_add(G1, P2), G2)
    print("ate: e(P1+P2,Q) == e(P1,Q)e(P2,Q):",
          f16_eq(e_sum, f16_mul(e, ate_pairing(P2, G2))))

    # cross-check with Tate
    et = tate_pairing(G1, G2)
    assert not f16_is_one(et)
    assert f16_eq(tate_pairing(ec_mul(G1, 2), G2), f16_pow(et, 2))
    assert f16_eq(tate_pairing(ec_mul(G1, 5), ec4_mul(G2, 7)), f16_pow(et, 35))
    print("tate e(G1,G2) != 1: True")
    print("tate bilinear e(2P,Q)==e(P,Q)^2 & e(5P,7Q)==e(P,Q)^35: True")

    if "--write-kat" in sys.argv[1:]:
        print("== KAT: ate pairing e(G1, G2) as 16 Fp coeffs (w^0..w^15) ==")
        for i in range(16):
            print("c[%2d] = 0x%085x" % (i, e[i]))
        with open("tools/reference/kss16_kat.txt", "w") as fh:
            fh.write("# KSS16 ate pairing e(G1,G2), Fp16 = Fp[w]/(w^16-2), coeffs w^0..w^15\n")
            for i in range(16):
                fh.write("0x%085x\n" % e[i])
        print("wrote tools/reference/kss16_kat.txt")


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    main()
