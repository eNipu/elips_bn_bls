# Why the pairing is bilinear — and how the tests prove it

This note explains, at the level of the mathematics and then of the code,
why the pairings this library computes are **bilinear**, **non-degenerate**,
and **take values in the r-th roots of unity** — and where each of those
facts is demonstrated numerically in the test suite.

The library ships four pairing-friendly curves:

| curve  | field   | embedding degree k | curve equation        | target group |
|--------|---------|--------------------|-----------------------|--------------|
| BLS12-381 / BLS12-461 | Fp  | 12 | y² = x³ + b           | μ_r ⊂ Fp¹²    |
| BN-462 | Fp      | 12                 | y² = x³ + b           | μ_r ⊂ Fp¹²    |
| KSS16  | Fp (339 bit) | 16          | y² = x³ + x (a = 1)   | μ_r ⊂ Fp¹⁶    |

BLS12 and BN realise G2 on a sextic twist E′(Fp2). KSS16 has no sextic twist
(6 ∤ 16), but 16/4 = 4, so its quartic twist lives over Fp⁴ = Fp[v]/(v⁴ − 2)
(v = w⁴): E′: y² = x³ + v⁻¹ x (v⁻¹ = ½ v³) embeds into E(Fp16) by
ψ(x, y) = (x·w², y·w³) onto G2 = ker(π − [p]) ⊂ E(Fp16)[r], where G2 points
are stored, and the pairing lands in μ_r ⊂ Fp16*.

---

## 1. The pairing as a function

For a curve E/Fp of order r (prime) with embedding degree k, let π be the
p-power Frobenius on E(Fp^k).  The **reduced Tate pairing** is

    t(P, Q) = f_{r,P}(Q)^{(p^k − 1)/r},      P ∈ E(Fp)[r],  Q ∈ E(Fp^k)/rE(Fp^k).

The **ate pairing** swaps the roles using the trace t (so #E(Fp) = p + 1 − t):

    a(P, Q) = f_{t−1, Q}(P)^{(p^k − 1)/r},    P ∈ E(Fp)[r],  Q ∈ ker(π − [p]) ⊂ E(Fp^k)[r].

Both are *pairings*: maps e : G1 × G2 → μ_r with

1. **bilinearity**  e([a]P, Q) = e(P, [a]Q) = e(P, Q)^a,
2. **non-degeneracy**  e(G1, G2) ≠ 1 for generators G1, G2.

The library computes the ate pairing on all four curves (`elips_pairing` for
BLS12/BN, `kss16_pairing` for KSS16) and also exposes the reduced Tate
pairing on KSS16 (`kss16_tate_pairing`) as an independent cross-check.

## 2. Why bilinearity holds

### 2.1 The Miller function and its divisor

For m ≥ 1 and Q ∈ E, the **Miller function** f_{m,Q} is the rational function
with divisor

    div(f_{m,Q}) = m(Q) − ([m]Q) − (m − 1)(O).

It is built recursively: f_{1,Q} = 1, and

    f_{m+n,Q} = f_{m,Q} · f_{n,Q} · l_{[m]Q,[n]Q} / v_{[m+n]Q},

where l_{A,B} is the line through A and B and v_C the vertical line through
C.  The key identity, immediate from the divisor, is

    f_{a·b, Q} = f_{a,Q}^b · f_{b,Q} · (line/vertical factors).

### 2.2 Bilinearity in the first argument (the Q side of the ate pairing)

Fix Q.  For P1, P2 ∈ E(Fp)[r] with disjoint supports from {Q, [m]Q, O}:

    f_{m,Q}(P1 + P2) = f_{m,Q}(P1) · f_{m,Q}(P2) · (vertical factors at P1+P2).

The vertical factors v_{[m]Q}(P1 + P2) etc. are of the form x_{P1+P2} − x_{[m]Q}.
After the final exponentiation by (p^k − 1)/r, every such "vertical line"
value lies in a proper subfield Fp^d with d | k, d < k — because x_P ∈ Fp for
P ∈ E(Fp) — and any element of Fp^d is killed by raising to the power
(p^k − 1)/(p^d − 1), which divides (p^k − 1)/r.  Hence the vertical factors
**vanish mod the final exponentiation**, and

    e(P1 + P2, Q) = e(P1, Q) · e(P2, Q),

which is additivity, i.e. bilinearity in the first argument (e([a]P, Q) =
e(P,Q)^a follows by induction on the binary expansion of a, using
f_{2,Q}(2P) = f_{2,Q}(P)^2 · (line/vertical) and the same vanishing).

### 2.3 Bilinearity in the second argument (the P side)

Use the recursion with m = a·b:

    f_{a·b, Q}(P) = f_{a,Q}(P)^b · f_{b, [a]Q}(P) · (lines/verticals).

On the r-torsion eigenspace ker(π − [p]), the Frobenius acts as [p], and the
Weil pairing satisfies e(P, π(Q)) = e(P, Q)^p.  Combined with p ≡ t − 1
(mod r) (KSS16: t − p = 1 mod r; BN/BLS12: the loop parameter is chosen so
that the same congruence holds mod r), one gets [a]Q-side scaling:

    e(P, [b]Q) = e(P, Q)^b,

again up to line/vertical factors that die in the final exponentiation for
the same subfield reason as above.

### 2.4 Why the image lands in μ_r

r | p^k − 1 (the definition of the embedding degree) and r² ∤ p^k − 1, so for
any f ∈ Fp^k*,  (f^{(p^k−1)/r})^r = f^{p^k − 1} = 1  (Fermat).  Therefore

    e(P, Q) ∈ μ_r = {ζ ∈ Fp^k* : ζ^r = 1}.

### 2.5 Why it is non-degenerate (Hess)

The ate pairing is non-degenerate on ker(π − [p]) because the loop parameter
m = t − 1 satisfies m ≡ p (mod r): if f_{m,Q}(P) were trivial for all P ∈
E(Fp)[r], the divisor relation would force Q into a smaller eigenspace than
ker(π − [p]), a contradiction (Hess's theorem on the ate pairing).  The tests
check this concretely: e(G1, G2) ≠ 1.

---

## 3. Numerical demonstration in the tests

### 3.1 KSS16 — `test/kss16_pairing_test.c` (CTest: `pairing.KSS16`)

| check | what it proves |
|-------|----------------|
| `e(G1, G2)` matches `test/kat/pairing_kss16.vec` | known-answer: the exact value is pinned |
| `e(G1, G2) != 1` | non-degeneracy |
| `e(G1, G2)^r == 1` | image in μ_r |
| `e([31]P, Q) == e(P,Q)^31` | bilinearity, 1st argument |
| `e(P, [11]Q) == e(P,Q)^11` | bilinearity, 2nd argument |
| `e([31]P, [11]Q) == e(P,Q)^341` | joint bilinearity |
| `e(P1+P2, Q) == e(P1,Q)·e(P2,Q)` | additivity (= bilinearity in Z) |
| Tate side: `t(G1,G2) != 1`, `t^r == 1` | the Tate pairing is also a pairing into μ_r |
| random Fp16 point rejected, identity rejected | subgroup validation, not just curve membership |

### 3.2 BLS12 / BN — `test/edge_test.c` `test_bilinearity()` (CTest: `edge.*`)

With fresh random scalars a, b:

- `e([a]G1, [b]G2) == e(G1, G2)^(ab)` — joint bilinearity,
- `e([a]G1, G2) == e(G1, G2)^a` and `e(G1, [b]G2) == e(G1, G2)^b` — each side,
- `e(P1+P2, Q) == e(P1,Q)·e(P2,Q)` — additivity,
- `e(G1, G2)^r == 1` and `e(G1, G2) != 1` — range and non-degeneracy.

(On BLS12 the fast final exponentiation returns e³ rather than e — see the
note on `pairing_final_exp_fast` in `include/elips/pairing.h`.  Since
gcd(3, r) = 1, e³ is still bilinear and non-degenerate, so all the identities
above hold unchanged; the KAT vector pins the exact e³ value.  On BN the
value is e exactly.)

### 3.3 KAT vectors

`test/kat/pairing_kss16.vec` (KSS16) and `test/kat/pairing_*.vec` (BLS12/BN)
pin exact pairing outputs for fixed generators, checked by
`test/pairing_test.c` / `test/kss16_pairing_test.c`.  A corrupted vector
fails (`pairing.detects_corruption`), so the oracle can actually fail.

---

## 4. Where each piece lives in the code

| piece | BLS12/BN | KSS16 |
|-------|----------|-------|
| Miller loop | `src/pairing/miller.c` (`pairing_miller`) | `src/pairing/kss16_pairing.c` (`kss16_miller` over NAF t−1 & `kss16_opt_ate_miller` over 35-bit x + p − 2p⁵, projective on E′(Fp⁴)) |
| final exponentiation | `pairing_final_exp_fast` ((p¹²−1)/r) | `kss16_final_exp` ((p⁸−1) easy + 8-stream base-p Shamir with 36M `fp16_sqr_cyc`) |
| G2 group law | `ep2_*` on the sextic twist E′(Fp2) | Projective E′(Fp⁴) inside Miller/subgroup + `ep16_*` on E(Fp16) |
| G2 subgroup check | `ep2_in_subgroup` (endomorphism) | `kss16_g2_in_subgroup` (Fp⁴ 2-descent + 35-bit [x]Q′ + π̃(Q′) = [2]π̃⁵(Q′)) |
| Fp^k arithmetic | `src/arith/fpx.c` (Fp2/Fp6/Fp12 tower) | `src/arith/fp16.c` + `src/arith/fp16_sqrt.c` (4-level Karatsuba tower + 72M sparse lines) |

## 5. KSS16 in one paragraph

KSS16 (Kachisa–Schaefer–Scott, k = 16) is parameterised by
x = 2³⁵ − 2³² − 2¹⁸ + 2⁸ + 1, with

    t = (2x⁵ + 41x + 35)/35,   r = (x⁸ + 48x⁴ + 625)/61250,
    p = (x¹⁰ + 2x⁹ + 5x⁸ + 48x⁶ + 152x⁵ + 240x⁴ + 625x² + 2398x + 3125)/980,

r prime (263 bit), p prime (339 bit), r | p¹⁶ − 1, and the curve is
**y² = x³ + x** over Fp (a = 1, b = 0, j = 1728): writing p = c² + d² with
c ≡ 1 (mod 4), the trace of y² = x³ + x is +2c = t, so r | #E(Fp) = p+1−t.
G2 = ker(π − [p]) ⊂ E(Fp16)[r]; the cofactor on E(Fp16) is
#E(Fp16)/r² (r² | #E(Fp16), so the projector [N16/r²] followed by
(π − 1) lands in G2).  The ate loop runs over m = t − 1 and the final
exponentiation is (p¹⁶ − 1)/r = (p⁸ − 1) · ((p⁸+1)/r), easy part
fro8(f)·f⁻¹, hard part a precomputed 39-limb exponent (`ELIPS_HARD_EXP`).
All constants are in `include/elips/kss16_params.h` and were verified
against an independent Python oracle (`tools/reference/kss16_ref.py`).
