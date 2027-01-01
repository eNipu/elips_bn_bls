# The Mathematics and Progressive Implementation of ELiPS

**From Algebraic First Principles and Python Reference Oracles to Constant-Time C11 and Dual-Architecture Assembly (x86-64 & AArch64)**

---

## Abstract & Reader's Guide

**ELiPS** (*Efficient Library for Pairing-based Systems*) implements bilinear pairings, elliptic-curve group arithmetic, RFC 9380 hash-to-curve, and IETF BLS digital signatures (`draft-irtf-cfrg-bls-signature`) across four pairing-friendly elliptic curves spanning three distinct algebraic families:

1. **BLS12-381** ($k = 12$, $j = 0$, 381-bit prime $p$, 255-bit prime subgroup order $r$)
2. **BLS12-461** ($k = 12$, $j = 0$, 461-bit prime $p$, 308-bit prime subgroup order $r$)
3. **BN-462** ($k = 12$, $j = 0$, 462-bit prime $p$, 462-bit prime curve order $r$)
4. **KSS16-339** ($k = 16$, $j = 1728$, 339-bit prime $p$, 263-bit prime subgroup order $r$)

This monograph is written so that any reader—cryptography researcher, protocol auditor, or systems engineer—can understand **every theorem, algebraic transformation, constant-time invariant, and hardware optimization in the library without reading raw source files first**.

Every layer of the library is presented in a strict **four-stage progressive order**:

1. **Stage I — Textbook Definition & Algebraic Proof:** The mathematical definition, ring/group structure, and complete correctness proof.
2. **Stage II — Progressive Mathematical Optimizations:** How naive textbook complexity is systematically reduced (Montgomery CIOS, Karatsuba & Chung–Hasan towers, lazy 768-bit $`\bmod\, pR`$ accumulation, Jacobian vs. homogeneous projective trade-offs, GLV/GLS endomorphism lattices, rotated sparse Miller lines, cyclotomic subgroup compression, and Vercauteren optimal ate lattices).
3. **Stage III — Independent Python Reference Oracle (`tools/reference/*.py`):** Clean, executable Python implementations written purely from the defining equations to generate known-answer test vectors (KATs) without sharing optimization machinery with C.
4. **Stage IV — Constant-Time C11 & Assembly (`src/...`):** Zero-dependency C11 with x86-64 (`mulx`/`adcx`/`adox`) and AArch64 (`mul`/`umulh`/`adds`/`adcs`/`sbcs`/`csel`) assembly. Opaque register barriers (`ct_mask`) guard against compiler-introduced timing leaks; static disassembly scans (`tools/verify/ct_branch_scan.py`) and statistical Welch-$`t`$ testing (`test/dudect_test.c`) look for any that remain. This is unaudited research code, not for production use.

```mermaid
flowchart TD
    BLS["Section 6: IETF BLS Signatures & Point Serialization<br/>(src/bls/bls.c, src/arith/serialize.c)"]
    H2C["Section 6: RFC 9380 Hash-to-Curve (SSWU + Isogeny / SVDW + Fast Cofactor)<br/>(src/hash/hash_to_curve.c, src/hash/h2c_tmpl.h)"]
    PAIR["Section 5: Optimal Ate Miller Loops, Multi-Pairing, Precomp & Final Exp<br/>(src/pairing/miller.c, src/pairing/kss16_pairing.c)"]
    EC["Section 4: Jacobian & Homogeneous Group Laws, GLV/GLS Ladders & Subgroup Checks<br/>(src/arith/ec.c, src/arith/ec_jacobian.h, src/arith/glv_scalar.h)"]
    TOWER["Section 3: Extension Towers Fp12 & Bit-Reversed Fp16 + Lazy 768-Bit Assembly<br/>(src/arith/fpx.c, src/arith/fp16.c, src/arith/fp*_x86_64.S, src/arith/fp*_aarch64.S)"]
    FP["Section 2: Base Field Fp (CIOS Montgomery, Batched Divsteps, ct_mask)<br/>(src/arith/fp.c, src/arith/wide.c, src/arith/ct.h, fp_mul_*.S, fp_addsub_*.S)"]
    CURVE["Section 1: Pairing-Friendly Curve Polynomials, Embedding Degrees & Twists<br/>(tools/reference/elips_ref.py, tools/reference/kss16_ref.py)"]

    CURVE --> FP --> TOWER --> EC --> PAIR
    EC --> H2C --> BLS
    PAIR --> BLS
```

### Contents

- [1. Pairing-Friendly Elliptic Curve Families & Twist Theory](#1-pairing-friendly-elliptic-curve-families--twist-theory)
- [2. Base Field 𝔽p, Constant-Time Discipline & Assembly Kernels](#2-base-field-𝔽_p-constant-time-discipline--assembly-kernels)
- [3. Extension Field Towers, Sparse Line Products & Lazy 768-Bit Reduction](#3-extension-field-towers-sparse-line-products--lazy-768-bit-reduction)
- [4. Elliptic Curve Group Laws, Endomorphisms, GLV/GLS Ladders & Subgroup Tests](#4-elliptic-curve-group-laws-endomorphisms-glvgls-ladders--subgroup-tests)
- [5. Bilinear Pairings: Miller Loops, Multi-Pairing, Precomputation & Final Exponentiation](MATHEMATICS-PART-2.md#5-bilinear-pairings-miller-loops-multi-pairing-precomputation--final-exponentiation)
- [6. RFC 9380 Hash-to-Curve, Point Serialization & IETF BLS Signatures](MATHEMATICS-PART-2.md#6-rfc-9380-hash-to-curve-point-serialization--ietf-bls-signatures)
- [7. End-to-End Complexity & Measured Performance Reference](MATHEMATICS-PART-2.md#7-end-to-end-complexity--measured-performance-reference)

Sections 5 to 7 are in [MATHEMATICS-PART-2.md](MATHEMATICS-PART-2.md), because GitHub stops drawing formulas in a file with this many.

---

## 1. Pairing-Friendly Elliptic Curve Families & Twist Theory

### 1.1 Polynomial Parametrizations

A pairing-friendly curve over $`𝔽_p`$ is generated by polynomial families $`(p(x), r(x), t(x)) \in ℚ[x]^3`$ evaluated at an integer seed ("mother parameter") $x \in ℤ$ such that $p(x)$ and $r(x)$ are prime, $`\#E(𝔽_p) = p + 1 - t`$ is divisible by $r$, and the **minimal embedding degree**
```math
k = \min\{j \in ℤ_{\ge 1} : r \mid (p^j - 1)\}
```
is small enough ($`k \in \{12, 16\}`$) for arithmetic in $`𝔽_{p^k}^*`$ to be tractable while $p^k$ resists tower number-field-sieve discrete-logarithm attacks ($`\gtrsim 128`$-bit security). Equivalently, $`r \mid \Phi_k(p)`$ and $`r \nmid \Phi_d(p)`$ for all proper divisors $d \mid k$, where $`\Phi_k`$ denotes the $`k`$-th cyclotomic polynomial.

#### Barreto–Lynn–Scott ($k = 12$, `ELIPS_FAMILY_BLS12`)
With $`\Phi_{12}(X) = X^4 - X^2 + 1`$:
```math
r(x) = x^4 - x^2 + 1, \qquad t(x) = x + 1, \qquad p(x) = \frac{(x - 1)^2(x^4 - x^2 + 1)}{3} + x.
```
Notice two immediate algebraic consequences:
1. $p(x) + 1 - t(x) = p(x) - x = \frac{(x - 1)^2}{3} r(x)$, so the $`G_1`$ cofactor is $`h_1 = \frac{(x - 1)^2}{3}`$.
2. Modulo $r(x)$, $p(x) \equiv x \pmod{r(x)}$, so the Frobenius power $p$ acts as the tiny seed $x$ modulo $`r`$!

ELiPS instantiates two BLS12 curves on $`E(𝔽_p) : y^2 = x^3 + 4`$ ($`j`$-invariant $0$):
- **BLS12-381:** $x = -\texttt{0xd201000000010000} = -(2^{63} + 2^{62} + 2^{60} + 2^{57} + 2^{48} + 2^{16})$ (Hamming weight 6; 381-bit $p \equiv 3 \pmod 4$, 6 limbs; 255-bit $r$).
- **BLS12-461:** $x = -2^{77} + 2^{50} + 2^{33}$ (signed weight 3; 461-bit $p \equiv 3 \pmod 4$, 8 limbs; 308-bit $r$).

#### Barreto–Naehrig ($k = 12$, `ELIPS_FAMILY_BN`)
```math
p(x) = 36x^4 + 36x^3 + 24x^2 + 6x + 1, \qquad r(x) = 36x^4 + 36x^3 + 18x^2 + 6x + 1, \qquad t(x) = 6x^2 + 1.
```
Here $`\#E(𝔽_p) = p(x) + 1 - t(x) = p(x) - 6x^2 = r(x)`$ **identically**, so $`h_1 = 1`$: every non-infinity $`𝔽_p`$-rational point on the curve already has prime order $r$. Furthermore, $p(x) - r(x) = 6x^2 \implies p \equiv 6x^2 \pmod r$.
- **BN-462:** $x = 2^{114} + 2^{101} - 2^{14} - 1$ on $`E(𝔽_p) : y^2 = x^3 - 4`$ (462-bit $p \equiv 3 \pmod 4$, 8 limbs; 462-bit $r$).

#### Kachisa–Schaefer–Scott ($k = 16$, `KSS16`)
On $`E(𝔽_p) : y^2 = x^3 + x`$ ($`j`$-invariant $1728$, Complex Multiplication discriminant $-4$):
```math
t(x) = \frac{2x^5 + 41x + 35}{35}, \qquad r(x) = \frac{x^8 + 48x^4 + 625}{61250},
```
```math
p(x) = \frac{x^{10} + 2x^9 + 5x^8 + 48x^6 + 152x^5 + 240x^4 + 625x^2 + 2398x + 3125}{980}.
```
Here $`\Phi_{16}(p) = p^8 + 1`$ is divisible by $r(x)$.
- **KSS16-339:** $x = 2^{35} - 2^{32} - 2^{18} + 2^8 + 1$ (35 bits, signed weight 5; 339-bit prime $p \equiv 5 \pmod 8$, $p \equiv 13 \pmod{16}$, 6 limbs; 263-bit prime $r$; 170-bit trace $t$).

---

### 1.2 Torsion Decomposition & Degree-$`d`$ Twists over $`𝔽_{p^{k/d}}`$

By the **Balasubramanian–Koblitz theorem**, since $`k > 1`$ and $r \mid p^k - 1$ with $`r^2 \nmid \#E(𝔽_p)`$, the full $`r`$-torsion lives over $`𝔽_{p^k}`$:
```math
E(𝔽_{p^k})[r] \cong (ℤ/rℤ) \times (ℤ/rℤ).
```
The $`p`$-power Frobenius endomorphism $`\pi_p : (x, y) \mapsto (x^p, y^p)`$ acts linearly on $`E(𝔽_{p^k})[r]`$ with characteristic polynomial $`\chi(\pi_p) = \pi_p^2 - [t]\pi_p + [p] = 0`$. Since $`\#E(𝔽_p) = p + 1 - t \equiv 0 \pmod r`$, we have $t \equiv p + 1 \pmod r$, so $\chi(T)$ splits over $`𝔽_r`$:
```math
T^2 - (p + 1)T + p = (T - 1)(T - p) \pmod r.
```
Because $`k > 1 \implies p \not\equiv 1 \pmod r`$, the eigenvalues $1$ and $p$ are distinct modulo $r$, giving a canonical direct-sum decomposition into two cyclic prime-order eigenspaces:
```math
G_1 = E(𝔽_{p^k})[r] \cap \ker(\pi_p - [1]) = E(𝔽_p)[r], \qquad G_2 = E(𝔽_{p^k})[r] \cap \ker(\pi_p - [p]).
```

Storing $`G_2`$ directly as points in $`E(𝔽_{p^k})`$ would require arithmetic in $`𝔽_{p^{12}}`$ or $`𝔽_{p^{16}}`$. Instead, we compress $`G_2`$ onto a **degree-$`d`$ twist** $E'$ defined over the subfield $`𝔽_{p^{k/d}}`$, where $d \le |\mathrm{Aut}(E)|$ divides $k$:

#### Case A: Sextic M-Twist over $`𝔽_{p^2}`$ for BLS12 and BN ($k = 12, d = 6, k/d = 2$)
Since $E : y^2 = x^3 + b$ has $j(E) = 0$, $`\mathrm{Aut}(E) \cong \mu_6`$. Let $`\xi = 1 + u \in 𝔽_{p^2} = 𝔽_p[u]/(u^2 + 1)`$ be a quadratic and cubic non-residue, and build $`𝔽_{p^{12}} = 𝔽_{p^2}[w]/(w^6 - \xi)`$ (via $v = w^2, v^3 = \xi$). Define the twisted curve over $`𝔽_{p^2}`$:
```math
E'(𝔽_{p^2}) : y'^2 = x'^3 + b\xi
```
and the untwisting isomorphism $`\Psi : E'(𝔽_{p^2}) \to E(𝔽_{p^{12}})`$ of this **M-type ("multiply") twist** (its coefficient $b\xi$ is that of $E$ multiplied by $\xi = w^6$):
```math
\Psi(x', y') = (x' w^{-2},\; y' w^{-3}).
```
**Proof of isomorphism:** Substituting $(x, y) = (x' w^{-2}, y' w^{-3})$ into $y^2 = x^3 + b$ and using $w^6 = \xi$:
```math
(y' w^{-3})^2 = y'^2 w^{-6} = (x'^3 + b\xi)\xi^{-1} = x'^3 w^{-6} + b = (x' w^{-2})^3 + b.
```
Furthermore, $`E'(𝔽_{p^2})`$ has unique order-$`r`$ subgroup $`E'(𝔽_{p^2})[r]`$, and $`\Psi(E'(𝔽_{p^2})[r]) = G_2 = \ker(\pi_p - [p]) \cap E(𝔽_{p^{12}})[r]`$.

#### Case B: Quartic D-Twist over $`𝔽_{p^4}`$ for KSS16 ($k = 16, d = 4, k/d = 4$)
Since $E : y^2 = x^3 + x$ has $j(E) = 1728$, $`\mathrm{Aut}(E) \cong \mu_4`$ ($d = 4$).

> [!IMPORTANT]
> **Theorem (Impossibility of an $`𝔽_{p^2}`$ $`G_2`$ Twist for KSS16):** Over $`𝔽_{p^2}`$, any twist of $E : y^2 = x^3 + x$ has Hasse bound $`\#\tilde{E}(𝔽_{p^2}) \le (p + 1)^2`$. More specifically, because $p \equiv 5 \pmod 8$, $p^2 \equiv 9 \pmod{16}$, whereas the only possible orders of twists of $y^2 = x^3 + x$ over $`𝔽_{p^2}`$ are $`p^2 + 1 \mp s_2`$ (with $`s_2 = t^2 - 2p`$) and $p^2 + 1 \mp 2p \dots$; none is divisible by $r$ because $k = 16$ implies $r \mid p^8 + 1$ and $r \nmid p^4 - 1$. Instead, $k / d = 16 / 4 = 4$: the unique minimal twist field carrying $`G_2`$ is **$`𝔽_{p^4}`$**!

**Proof & Construction of the $`𝔽_{p^4}`$ Quartic D-Twist:**
Let $`t_2 = t^2 - 2p`$ and $`t_4 = t_2^2 - 2p^2`$ be the untwisted Frobenius traces of $E$ over $`𝔽_{p^2}`$ and $`𝔽_{p^4}`$. Because $j(E) = 1728$ has Complex Multiplication by $`ℤ[i]`$, the Frobenius discriminant over $`𝔽_{p^4}`$ satisfies $`4p^4 - t_4^2 = s_4^2`$ for a unique positive integer $`s_4 \in ℤ_{> 0}`$. Over $`𝔽_{p^8}`$, the untwisted trace is $`t_8 = t_4^2 - 2p^4`$, so $`\#E(𝔽_{p^{16}}) = (p^8 + 1 - t_8)(p^8 + 1 + t_8)`$ has quadratic-twist factor:
```math
p^8 + 1 + t_8 = (p^4 - 1)^2 + t_4^2 = (p^4 + 1)^2 - (4p^4 - t_4^2) = (p^4 + 1 - s_4)(p^4 + 1 + s_4).
```
The two proper quartic twists of $E$ over $`𝔽_{p^4}`$ have orders $`p^4 + 1 \mp s_4`$, and evaluating on the KSS16 polynomials yields $`r \mid (p^4 + 1 + s_4)`$ (twist trace $`t_4' = -s_4`$).

In $`𝔽_{p^{16}} = 𝔽_p[w]/(w^{16} - 2)`$, set $v = w^4$, so $`𝔽_{p^4} = 𝔽_p[v]/(v^4 - 2)`$ with $`v^{-1} = \frac{1}{2}v^3 \in 𝔽_{p^4}`$. Because $p \equiv 13 \pmod{16}$, write $p - 1 = 4u$ with $u \equiv 3 \pmod 4$ odd; then $\frac{p^4 - 1}{16} = u \cdot \frac{(p+1)(p^2+1)}{4}$ is an odd multiple of $u$, and since $(\frac{2}{p}) = -1$ ($p \equiv 5 \pmod 8$), Euler's quartic character of $v^{-1}$ in $`𝔽_{p^4}^*`$ is:
```math
(v^{-1})^{(p^4 - 1)/4} = 2^{-(p^4 - 1)/16} \in \mu_4(𝔽_p) \setminus \{\pm 1\}, \qquad (v^{-1})^{(p^4 - 1)/2} = -1.
```
Thus $v^{-1}$ is a **proper quartic non-residue** in $`𝔽_{p^4}^*`$ whose minimal fourth root $w^{-1}$ generates the full $`𝔽_{p^{16}}`$. Defining
```math
E'(𝔽_{p^4}) : y'^2 = x'^3 + v^{-1} x', \qquad \#E'(𝔽_{p^4}) = p^4 + 1 + s_4
```
and the untwisting isomorphism $`\psi : E'(𝔽_{p^4}) \to E(𝔽_{p^{16}})`$ of this **D-type ("divide") twist** (its coefficient $v^{-1}$ is that of $E$ divided by $v = w^4$) by
```math
\psi(x', y') = (x' w^2,\; y' w^3),
```
we verify $(y' w^3)^2 = (x'^3 + v^{-1} x') w^6 = (x' w^2)^3 + (x' w^2)$ since $v w^2 = w^6$, and $`\psi\bigl(E'(𝔽_{p^4})[r]\bigr) = G_2 = \ker(\pi_p - [p]) \cap E(𝔽_{p^{16}})[r]`$.

#### Stage III vs. Stage IV — Curve & Twist Representation

```python
# Stage III: tools/reference/elips_ref.py (M-twist over Fp2 for BLS12 / BN)
class EFp2:
    @staticmethod
    def b_twist(curve):
        return Fp2(curve.p, curve.b_signed, 0).mul_xi()   # b' = b * (1 + u)

# Stage III: tools/reference/pairing_ref.py (Untwisting E'(Fp2) -> E(Fp12))
def untwist(cv, xq, yq):
    w = _w(cv.p)
    winv = w.inv()
    return Pt12(fp2_into_fp12(xq) * winv.sqr(),
                fp2_into_fp12(yq) * (winv.sqr() * winv), cv.p)
```

```c
/* Stage IV: src/arith/ec.c — curve constants over Fp and Fp2 */
void ep_curve_b(fp_t b)   { fp_copy(b, EP_CURVE_B); }
void ep2_curve_b(fp2_t b)
{
    fp_t t;
    ep_curve_b(t);
    fp_copy(b[0], t);
    fp_set_zero(b[1]);
    fp2_mul_xi(b, b);     /* b' = b * xi in Montgomery representation */
}
```

---

## 2. Base Field $`𝔽_p`$, Constant-Time Discipline & Assembly Kernels

### 2.1 Multi-Precision Limb Representation & The Compiler Branch Hazard (`ct.h`)

An element of $`𝔽_p`$ is stored in fixed little-endian limb arrays `typedef uint64_t limb_t; typedef limb_t fp_t[FP_LIMBS];` with $`n = \texttt{FP\_LIMBS} \in \{6, 8\}`$:
```math
A = \sum_{i=0}^{n-1} a_i 2^{64i}, \qquad 0 \le A < p < 2^{64n - 1}.
```

#### Why Branchless C Alone Is Not Constant-Time
In cryptographic C code, conditional assignment `r = cond ? a : b` ($`cond \in \{0, 1\}`$) is written using a full-width bitmask:
```math
\text{mask} = 0 - \text{cond} \in \{\texttt{0x0000000000000000},\; \texttt{0xffffffffffffffff}\}, \qquad r_i = (a_i \mathbin{\&} \text{mask}) \mathbin{|} (b_i \mathbin{\&} \neg\text{mask}).
```
However, modern optimizing compilers (Clang/LLVM and GCC at `-O2`/`-O3`) perform value-range analysis on `mask = 0 - cond`, prove $`\text{mask} \in \{0, -1\}`$, recognize the idiom as `cond ? a : b`, and **rewrite it into secret-dependent hardware leaks**:
1. **x86-64 conditional jumps:** `setb %r8b ; test $0x1, %r8b ; je ...` (observed in `glv_divrem`) or `sub %rbx, %r10 ; js ...` (observed in `fp_inv`'s `redc_lin`).
2. **AArch64 fused bit-test branches:** `cset w10, lo ; ... ; tbnz w10, #0x0, ...` (observed in `wide.c` when unlaundered) or `tbnz x20, #0x3f, ...` (branching on bit 63 of a signed 64-bit borrow limb).
3. **AArch64 pointer-selection cache-line leaks:** `csel x8, x2, x1, eq ; ldr x9, [x8]` — selecting the *pointer* `a` vs. `b` and reading only the chosen array from cache!

#### The Solution: Empty-Assembly Value Barrier + Two Automated Gates
`src/arith/ct.h` launders every 2-valued mask through an empty inline-assembly block with a read-write register constraint `"+r"(m)`:

```c
/* Stage IV: src/arith/ct.h */
static inline limb_t ct_mask(limb_t m)
{
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+r"(m));
#endif
    return m;
}
```

This emits **zero CPU instructions**, costs **zero cycles**, and severs LLVM/GCC's value-range proof so the compiler is forced to emit bitwise `and`/`bic`/`orr` across both operands unconditionally. Two automated verification gates enforce this invariant in CI:
- **Structural gate (`tools/verify/ct_branch_scan.py`):** Disassembles every compiled `.o` file across all four curves on both x86-64 (`objdump`) and AArch64 (`llvm-objdump`), rejecting any compiler-lowered mask branch or pointer-`csel` load outside the single deliberate negative control `fp_inv_vartime`.
- **Statistical gate (`test/dudect_test.c`):** Runs Reparaz–Balasch–Verbauwhede's Welch two-sample $`t`$-test (`dudect`) with percentile cropping across `fp_add`, `fp_sub`, `fp_mul`, `fp_cselect`, `fp_inv`, `ep_mul_glv`, `ep2_mul_glv`, `gt_exp_ct`, and `hash_to_g1`/`g2`, alongside a positive leak control (`fp_inv_vartime`) asserting the timer actually detects timing variance ($|t| \gg 10$).

---

### 2.2 Branchless Modular Addition and Subtraction (`fp_add`, `fp_sub`)

#### Stage I — Mathematical Invariant
Given reduced inputs $`a, b \in [0, p)`$:
- **Addition:** $`0 \le a + b \le 2p - 2 < 2p`$, so $`(a + b) \bmod p = \begin{cases} a + b & \text{if } a + b < p, \\ a + b - p & \text{if } a + b \ge p. \end{cases}`$
- **Subtraction:** $`-p < a - b < p`$, so $`(a - b) \bmod p = \begin{cases} a - b & \text{if } a \ge b, \\ a - b + p & \text{if } a < b. \end{cases}`$

#### Stage II $\to$ IV — From 3-Pass Portable C to Hardware Flag Chains
In C11, hardware carry/borrow flags (`CF` on x86-64, `NZCV.C` on AArch64) are inaccessible, so `fp_add_portable` synthesizes carries via unsigned comparisons `(s < a[i])` across three memory passes. In pairing workloads, Karatsuba towers and Miller line combinations spend **nearly half of all arithmetic instructions** in `fp_add` and `fp_sub`, so baseline-ISA assembly yields an immediate 15–37% pairing speedup.

> [!NOTE]
> **Architectural Flag Polarity (x86-64 `sbb` vs. AArch64 `sbcs`):**
> On x86-64, `sub`/`sbb` sets `CF = 1` on **borrow** ($`a < b`$) and `CF = 0` on no borrow.
> On AArch64, `subs`/`sbcs` uses an **inverted borrow flag**: `C = 1` (`cs`/`hs`) means **no borrow** ($a \ge b$), while `C = 0` (`cc`/`lo`) means **borrow occurred** ($`a < b`$).
> In `elips_fp_add_6_aarch64`, after computing $s = a + b$ with top carry $`c \in \{0, 1\}`$ (`adc x16, xzr, xzr`) and $d = s - p$, executing `sbcs xzr, x16, xzr` computes $c - 0 - (1 - C)$. This final step borrows (`C = 0`, condition `cc`) **if and only if** $c = 0$ and $`s < p`$—the exact case where $s$ is already reduced!

```python
# Stage III: tools/reference/elips_ref.py
(a + b) % p
(a - b) % p
```

```c
/* Stage IV (Portable C): src/arith/fp.c */
void fp_add_portable(fp_t r, const fp_t a, const fp_t b)
{
    fp_t t, red;
    limb_t carry  = add_carry(t, a, b);
    limb_t borrow = sub_borrow(red, t, FP_MODULUS);
    limb_t take   = (limb_t)0 - (carry | (borrow ^ 1));
    fp_cselect(r, red, t, take);
}
```

```asm
/* Stage IV (AArch64 6-limb zero-frame assembly): src/arith/fp_addsub_aarch64.S */
SYM(elips_fp_add_6_aarch64):
    ldp     x4,  x5,  [x1, #0]
    ldp     x6,  x7,  [x1, #16]
    ldp     x8,  x9,  [x1, #32]
    ldp     x10, x11, [x2, #0]
    ldp     x12, x13, [x2, #16]
    ldp     x14, x15, [x2, #32]

    adds    x4,  x4,  x10
    adcs    x5,  x5,  x11
    adcs    x6,  x6,  x12
    adcs    x7,  x7,  x13
    adcs    x8,  x8,  x14
    adcs    x9,  x9,  x15
    adc     x16, xzr, xzr               /* x16 = carry out (0 or 1) */

    ldp     x10, x11, [x3, #0]
    ldp     x12, x13, [x3, #16]
    ldp     x14, x15, [x3, #32]

    subs    x10, x4,  x10
    sbcs    x11, x5,  x11
    sbcs    x12, x6,  x12
    sbcs    x13, x7,  x13
    sbcs    x14, x8,  x14
    sbcs    x15, x9,  x15
    sbcs    xzr, x16, xzr               /* C = 0 (cc) iff x16 == 0 and s < p */

    csel    x4,  x4,  x10, cc
    csel    x5,  x5,  x11, cc
    csel    x6,  x6,  x12, cc
    csel    x7,  x7,  x13, cc
    csel    x8,  x8,  x14, cc
    csel    x9,  x9,  x15, cc

    stp     x4,  x5,  [x0, #0]
    stp     x6,  x7,  [x0, #16]
    stp     x8,  x9,  [x0, #32]
    ret
```

---

### 2.3 CIOS Montgomery Multiplication & The Spare-Bit No-Overflow Theorem

#### Stage I — Montgomery Domain
Fix the Montgomery radix $R = 2^{64n}$ ($\gcd(R, p) = 1$ since $p$ is odd). Each residue $`x \in 𝔽_p`$ is represented in Montgomery form $`\tilde{x} = x R \bmod p \in [0, p)`$. Let
```math
n_0 = -p^{-1} \bmod 2^{64} \quad \Longleftrightarrow \quad p \cdot n_0 \equiv -1 \pmod{2^{64}}.
```
Montgomery multiplication computes $\mathrm{MontMul}(\tilde{x}, \tilde{y}) = \tilde{x}\tilde{y} R^{-1} \bmod p = (xy)R \bmod p = \widetilde{xy}$ without trial division. Converting into Montgomery form (`fp_from_limbs`) computes $\mathrm{MontMul}(x, R^2 \bmod p)$; converting back (`fp_to_limbs`) computes $\mathrm{MontMul}(\tilde{x}, 1)$.

#### Stage II — Coarsely Integrated Operand Scanning (CIOS) & No-Overflow Proof
Koç–Acar–Kaliski's **CIOS** algorithm interleaves row-by-row multiplication $`T \leftarrow T + A \cdot b_i`$ with single-word Montgomery reduction $`m_i = T_0 \cdot n_0 \bmod 2^{64}`$, $`T \leftarrow (T + m_i \cdot p) / 2^{64}`$ across $i = 0, \dots, n - 1$.

In general CIOS, $T$ requires $n + 2$ words ($64n + 128$ bits). However, every prime in ELiPS has **at least one spare bit** below the word boundary:
```math
p < 2^{64n - 1}
```
(381 $`< 383`$ and 339 $`< 383`$ for $n = 6$; 461 $`< 511`$ and 462 $`< 511`$ for $n = 8$, enforced at compile time via `_Static_assert` in `src/arith/fp.c`).

**Theorem (Spare-Bit $`(n+1)`$-Word CIOS Bound):** Let $`p < 2^{64n - 1}`$ and $`0 \le A, B < p`$. If $`0 \le T_{\text{in}} < 2p`$ on entry to round $`i \in \{0, \dots, n-1\}`$, then:
1. After the product step $`T' = T_{\text{in}} + A \cdot b_i`$ (with $`b_i \le 2^{64} - 1`$ and $A \le p - 1$):

   $`\displaystyle T' < 2p + (2^{64} - 1)p = (2^{64} + 1)p.`$

2. Since $`m_i = (T'_0 \cdot n_0) \bmod 2^{64} \le 2^{64} - 1`$ satisfies $`T'_0 + m_i p_0 \equiv T'_0(1 - p_0 p_0^{-1}) \equiv 0 \pmod{2^{64}}`$, the sum $`T'' = T' + m_i p`$ is **exactly divisible by $`2^{64}`$**, and satisfies:

   $`\displaystyle T'' < (2^{64} + 1)p + (2^{64} - 1)p = 2 \cdot 2^{64} p < 2 \cdot 2^{64} \cdot 2^{64n - 1} = 2^{64(n + 1)}.`$

3. Dividing by $2^{64}$ yields $`T_{\text{out}} = T'' / 2^{64} < 2p`$.

**Two microarchitectural consequences follow immediately from this theorem:**
- **Zero $`(n+2)`$-th word:** $`T'' < 2^{64(n+1)}`$ fits strictly inside **$`n + 1`$ 64-bit registers** (`t0..t6` for 6 limbs; `t0..t8` for 8 limbs) with **zero carry out of the top word**.
- **Zero-copy register rotation & single final subtraction:** Because $`T''_0 = 0`$ at the end of every round, shifting $T''$ right by 64 bits simply renames `(t0, t1, ..., tn)` to `(t1, ..., tn, t0)` where `t0` is already `0`! At the end of round $n - 1$, $`T < 2p`$, so **one** branchless subtraction of $p$ reduces $T$ into $`[0, p)`$.

#### Stage IV — Dual-Architecture Hardware Scheduling (`x86-64` vs. `AArch64`)
- **x86-64 (`src/arith/fp_mul_x86_64.S`, BMI2 + ADX):** `mulx` computes 128-bit products `(lo, hi)` without modifying `RFLAGS`, while `adcx` (using `CF`) and `adox` (using `OF`) advance two independent hardware carry chains in parallel—one summing the low halves, the other summing the high halves!
- **AArch64 (`src/arith/fp_mul_aarch64.S`, baseline ARMv8-A):** ARMv8-A has only one carry flag `NZCV.C`, **but `mul` and `umulh` do not touch `NZCV` at all**. Thus `ROUND6` issues three `mul` instructions ahead of `adds`, then interleaves the remaining `mul` instructions *between* `adcs` instructions to hide multiply latency inside an unbroken carry chain, followed by a second contiguous `umulh` + `adds`/`adcs` pass.

```c
/* Stage IV (Portable C11 CIOS): src/arith/fp.c */
void fp_mul_portable(fp_t r, const fp_t a, const fp_t b)
{
    limb_t t[FP_LIMBS + 2];
    memset(t, 0, sizeof t);

    for (int i = 0; i < NLIMB; i++) {
        dlimb_t c = 0;
        for (int j = 0; j < NLIMB; j++) {
            c += (dlimb_t)a[j] * b[i] + t[j];
            t[j] = (limb_t)c;
            c >>= 64;
        }
        c += t[NLIMB]; t[NLIMB] = (limb_t)c; t[NLIMB + 1] = (limb_t)(c >> 64);

        limb_t m = t[0] * FP_MONT_N0;
        c = ((dlimb_t)t[0] + (dlimb_t)m * FP_MODULUS[0]) >> 64;
        for (int j = 1; j < NLIMB; j++) {
            c += (dlimb_t)m * FP_MODULUS[j] + t[j];
            t[j - 1] = (limb_t)c;
            c >>= 64;
        }
        c += t[NLIMB];
        t[NLIMB - 1] = (limb_t)c;
        t[NLIMB]     = t[NLIMB + 1] + (limb_t)(c >> 64);
    }

    fp_t red;
    limb_t borrow = sub_borrow(red, t, FP_MODULUS);
    limb_t take = (limb_t)0 - ((t[NLIMB] != 0) | (borrow ^ 1));
    fp_cselect(r, red, t, take);
}
```

---

### 2.4 Constant-Time Wide Modular Reduction (`elips_mod_wide`)

RFC 9380 `hash_to_field` (e.g., 512-bit uniform bytes mod 381-bit $p$) and HKDF `KeyGen` (384-bit uniform bytes mod 255-bit $r$) require reducing an $`n_n`$-limb integer $W$ modulo an arbitrary $`d_n`$-limb modulus $m$ ($`m \in \{p, r\}`$) **without precomputed Barrett/Montgomery constants for $`r`$** and **without linking GMP**.

`src/arith/wide.c` implements **seeded MSB-first constant-time binary long division**:
1. **Top-Limb Seeding Optimization (2.6$`\times`$ speedup):** Because $m$ has a non-zero top limb $`m_{d_n - 1} \ge 1`$, $`m \ge 2^{64(d_n - 1)}`$. Any $`(d_n - 1)`$-limb integer is strictly $`< 2^{64(d_n - 1)} \le m`$. Seeding `acc` directly with the top $`d_n - 1`$ limbs of $W$ skips $`64(d_n - 1)`$ bit-shifts (cutting 512 iterations down to 192 on BLS12-381!).
2. **Per-Bit Invariant:** At each remaining bit `bit` from $`64(n_n - d_n + 1) - 1`$ down to $0$, `acc < m` before shifting implies `2 * acc + bit_val < 2m`, so **one** `ct_mask`-protected subtraction of $m$ restores `acc < m` in $`(d_n + 1)`$ limbs.

---

### 2.5 Constant-Time Modular Inversion: Batched Bernstein–Yang `divsteps` (`fp_inv`)

#### Stage I — Textbook Fermat vs. Extended Binary GCD
Computing $a^{-1} \equiv a^{p-2} \pmod p$ via square-and-multiply costs $`\sim 1.5 \log_2 p`$ multiplications ($`\sim 570`$M on BLS12-381). Classical binary extended GCD is faster ($`\sim 3`$–$`6\times`$), **but branches on operand parities and magnitudes at every step**, leaking the secret.

#### Stage II — Bernstein–Yang `divsteps` (`ePrint 2019/266`) & 62-Step Register Batching
Bernstein and Yang replace variable-time Euclidean steps with a uniform state transition on $(\delta, f, g) \in ℤ^3$ with $f$ always **odd**:
```math
\mathrm{divstep}(\delta, f, g) = \begin{cases} \bigl(1 - \delta,\; g,\; (g - f)/2\bigr) & \text{if } \delta > 0 \text{ and } g \equiv 1 \pmod 2 \quad (\text{Case A}), \\[4pt] \bigl(1 + \delta,\; f,\; (g + (g \bmod 2)f)/2\bigr) & \text{otherwise} \quad (\text{Case B}). \end{cases}
```

**Why 62 steps batch exactly in 64-bit registers:**
1. Notice that $(g \mp f)$ is always even whenever $g$ is odd (since $f$ is odd), and $g + 0 \cdot f = g$ is even whenever $g$ is even, so division by $2$ is always exact, and the new $f$ ($g$ in Case A, $f$ in Case B) is **always odd**.
2. Crucially, the branch decision $`(\delta > 0) \land (g \bmod 2 = 1)`$ depends **only on $\delta$ and the lowest bit of $`g`$**. Across $`K = 62 < 64`$ consecutive steps, the lowest bit of $g$ only ever depends on the initial lowest 62 bits of $f$ and $`g`$! Thus `divsteps` executes 62 steps purely on 64-bit scalars `(delta, F[0], G[0])` in registers—**with zero multi-precision operations and zero high-bit approximation**—accumulating an exact $2 \times 2$ integer transition matrix $`M = \begin{pmatrix} u & v \\ q & r \end{pmatrix}`$ ($|u| + |v| \le 2^{62}$, $|q| + |r| \le 2^{62}$) such that:

   $`\displaystyle \begin{pmatrix} F_{\text{next}} \\ G_{\text{next}} \end{pmatrix} = \frac{1}{2^{62}} \begin{pmatrix} u & v \\ q & r \end{pmatrix} \begin{pmatrix} F \\ G \end{pmatrix}.`$

3. Simultaneously, tracking $(d, e) \in (ℤ/pℤ)^2$ initialized to $(0, 1)$ alongside $`(F, G) = (p, a_{\text{plain}})`$ preserves the loop invariant:

   $`\displaystyle F \equiv 2^{2b} \cdot d \cdot a_{\text{plain}} \pmod p, \qquad G \equiv 2^{2b} \cdot e \cdot a_{\text{plain}} \pmod p`$

   after $b$ blocks! Why the factor $`2^{2b}`$? Because `mat_shift` shifts $(F, G)$ right by $K = 62$ bits per block, whereas `redc_lin` applies **one 64-bit Montgomery step** (`(u*d + v*e + m*p) >> 64`), dividing $(d, e)$ by $2^{64}$ per block! After $`B = \texttt{INV\_BLOCKS} = \lceil 3 \cdot \texttt{FP\_BITS} / 62 \rceil`$ blocks ($B = 19$ for BLS12-381, $B = 23$ for 461/462-bit primes, $B = 17$ for KSS16), $G = 0$ and $F = \pm 1$, so after conditionally negating $d$ when $F = -1$:

   $`\displaystyle d \equiv a_{\text{plain}}^{-1} \cdot 2^{-2B} \pmod p.`$

4. **Derivation of `FP_INV_FIX`:** The input $`\tilde{a} = a_{\text{plain}} \cdot R \bmod p`$ was converted out of Montgomery form (`fp_to_limbs(G, a)`), so $`a_{\text{plain}} = a`$, and we want $\widetilde{a^{-1}} = a^{-1} R \bmod p$. Since `fp_mul(out, d, FP_INV_FIX)` computes $`d \cdot \texttt{FP\_INV\_FIX} \cdot R^{-1} \bmod p`$:

   $`\displaystyle d \cdot \texttt{FP\_INV\_FIX} \cdot R^{-1} \equiv \bigl(a^{-1} 2^{-2B}\bigr) \cdot \texttt{FP\_INV\_FIX} \cdot R^{-1} \stackrel{!}{\equiv} a^{-1} R \pmod p \implies \texttt{FP\_INV\_FIX} = 2^{2B} R^2 \bmod p!`$

5. Finally, $a = 0$ has no inverse and is mapped branchlessly to $0$ via `fp_cselect`.

#### Stage III vs. Stage IV — `divstep_ref.py` vs. `src/arith/fp.c`

```python
# Stage III: tools/reference/divstep_ref.py
def divsteps(delta, f, g, k=62):
    u, v, q, r = 1, 0, 0, 1
    for _ in range(k):
        if delta > 0 and (g & 1):
            delta, f, g = 1 - delta, g, (g - f) >> 1
            u, v, q, r = 2 * q, 2 * r, q - u, r - v
        else:
            c = g & 1
            delta, g = 1 + delta, (g + c * f) >> 1
            u, v, q, r = 2 * u, 2 * v, c * u + q, c * v + r
    return delta, u, v, q, r
```

```c
/* Stage IV (Constant-Time Branchless C): src/arith/fp.c */
static void divsteps(int64_t *deltap, limb_t f, limb_t g,
                     int64_t *up, int64_t *vp, int64_t *qp, int64_t *rp)
{
    int64_t u = 1, v = 0, q = 0, r = 1, delta = *deltap;
    for (int i = 0; i < INV_K; i++) {
        limb_t podd = (limb_t)0 - (limb_t)(g & 1u);
        /* Arithmetic shift of (delta - 1): ~0 iff delta >= 1, 0 iff delta <= 0 */
        limb_t pos  = ~(limb_t)(uint64_t)((int64_t)(delta - 1) >> 63);
        limb_t m    = podd & pos;
        int64_t im  = (int64_t)m;

        delta = 1 + ((delta ^ im) - im);                     /* m ? 1-delta : 1+delta */
        limb_t nf = f ^ ((f ^ g) & m);                       /* m ? g : f             */
        limb_t cf = f & podd;
        limb_t t  = g + ((cf ^ m) - m);                      /* m ? g - f : g + c*f   */

        int64_t nu = (int64_t)((limb_t)u ^ (((limb_t)u ^ (limb_t)q) & m));
        int64_t nv = (int64_t)((limb_t)v ^ (((limb_t)v ^ (limb_t)r) & m));
        limb_t  cu = (limb_t)u & podd, cv = (limb_t)v & podd;
        q = q + (int64_t)((cu ^ m) - m);
        r = r + (int64_t)((cv ^ m) - m);
        u = (int64_t)((limb_t)nu << 1);
        v = (int64_t)((limb_t)nv << 1);
        f = nf;
        g = t >> 1;
    }
    *deltap = delta; *up = u; *vp = v; *qp = q; *rp = r;
}
```

---

### 2.6 Modular Square Roots (`fp_sqrt` & Tonelli–Shanks)

- **$`p \equiv 3 \pmod 4`$ (BLS12-381, BLS12-461, BN-462):** If $a = y^2 \neq 0$, Euler's criterion $a^{(p-1)/2} \equiv 1 \pmod p$ implies $\bigl(a^{(p+1)/4}\bigr)^2 = a^{(p+1)/2} = a \cdot a^{(p-1)/2} = a$. `fp_sqrt` computes $c = a^{(p+1)/4} \bmod p$, tests `ok = fp_eq(c^2, a)`, and selects `r = ok ? c : 0` under `ct_mask`.
- **$`p \equiv 5 \pmod 8`$ and $`𝔽_{p^{16}}`$ (KSS16):** Since $4 \mid (p - 1)$ (and $`2^S \parallel (p^{16} - 1)`$), no fixed single-power formula works over all residues; `fp16_sqrt.c` factors $q - 1 = 2^S Q$ ($Q$ odd) and executes Tonelli–Shanks in the 2-Sylow subgroup of $`𝔽_{p^{16}}^*`$.

---

## 3. Extension Field Towers, Sparse Line Products & Lazy 768-Bit Reduction

### 3.1 The $`𝔽_{p^{12}}`$ Tower ($k = 12$: $`𝔽_p \to 𝔽_{p^2} \to 𝔽_{p^6} \to 𝔽_{p^{12}}`$)

For BLS12 and BN primes, $p \equiv 3 \pmod 4$ makes $-1$ a quadratic non-residue in $`𝔽_p`$, and $\xi = 1 + u$ is neither a square nor a cube in $`𝔽_{p^2}`$ (since $`N_{𝔽_{p^2}/𝔽_p}(1 + u) = 1^2 + 1^2 = 2`$ is checked non-cube/non-square appropriately so $X^6 - \xi$ is irreducible over $`𝔽_{p^2}`$ by Rabin's criterion). ELiPS builds the 1-2-6-12 tower:
```math
𝔽_{p^2} = 𝔽_p[u]/(u^2 + 1), \qquad 𝔽_{p^6} = 𝔽_{p^2}[v]/(v^3 - \xi), \qquad 𝔽_{p^{12}} = 𝔽_{p^6}[w]/(w^2 - v).
```
In memory, $`f \in 𝔽_{p^{12}}`$ is stored as `fp12_t = fp6_t[2]` with $`d_0 = (g_0, g_2, g_4)`$ (even powers $1, w^2, w^4$) and $`d_1 = (g_1, g_3, g_5)`$ (odd powers $w, w^3, w^5$):
```math
f = \underbrace{(g_0 + g_2 v + g_4 v^2)}_{d_0 \in 𝔽_{p^6}} + \underbrace{(g_1 + g_3 v + g_5 v^2)}_{d_1 \in 𝔽_{p^6}} w = \sum_{i=0}^{5} g_i w^i, \qquad g_i \in 𝔽_{p^2}.
```

#### Algebraic Cost Reductions Across Every Tower Level (`src/arith/fpx.c`)
Let $M, S, I$ denote $`𝔽_p`$ multiplications, squarings ($S = M$ in $`𝔽_p`$), and inversions, and let $`M_k, S_k, I_k`$ denote operations in $`𝔽_{p^k}`$:

| Level | Operation | Textbook Formula | Optimized Algebraic Identity in ELiPS | $`𝔽_p`$ Mul Cost |
|---|---|---|---|---|
| $`𝔽_{p^2}`$ | `fp2_mul_xi` | $`(a_0 + a_1 u)(1 + u)`$ | $`(a_0 - a_1) + (a_0 + a_1)u`$ | $0M$ ($2$ add/sub) |
| $`𝔽_{p^2}`$ | `fp2_mul` | $4M$ schoolbook | $`t_0 = a_0 b_0,\; t_1 = a_1 b_1,\; (t_0 - t_1) + \bigl((a_0+a_1)(b_0+b_1) - t_0 - t_1\bigr)u`$ | $3M$ |
| $`𝔽_{p^2}`$ | `fp2_sqr` | $3M$ Karatsuba | $`(a_0 + a_1)(a_0 - a_1) + (2 a_0 a_1)u`$ | $2M$ ($`S_2 = \frac{2}{3}M_2`$!) |
| $`𝔽_{p^2}`$ | `fp2_inv` | Extended GCD | $`(a_0 - a_1 u)\cdot (a_0^2 + a_1^2)^{-1}`$ | $4M + 1I$ |
| $`𝔽_{p^6}`$ | `fp6_mul` | $`9 M_2 = 27M`$ | 3-term Karatsuba with $v^3 = \xi$: $`t_i = a_i b_i`$, $`c_0 = t_0 + \xi((a_1+a_2)(b_1+b_2) - t_1 - t_2)`$, $`c_1 = ((a_0+a_1)(b_0+b_1) - t_0 - t_1) + \xi t_2`$, $`c_2 = ((a_0+a_2)(b_0+b_2) - t_0 - t_2) + t_1`$ | $`6 M_2 = 18M`$ |
| $`𝔽_{p^6}`$ | `fp6_sqr` | $`6 M_2 = 18M`$ | Cross-terms via squarings $`2 a_i a_j = (a_i + a_j)^2 - a_i^2 - a_j^2`$ | $`6 S_2 = 12M`$ |
| $`𝔽_{p^6}`$ | `fp6_inv` | $`I_6`$ directly | Adjoint $(A, B, C)$ over norm $`F = c_0 A + \xi(c_2 B + c_1 C) \in 𝔽_{p^2}`$: $`A = c_0^2 - \xi c_1 c_2,\; B = \xi c_2^2 - c_0 c_1,\; C = c_1^2 - c_0 c_2`$ | $`9 M_2 + 3 S_2 + I_2 = 37M + 1I`$ |
| $`𝔽_{p^{12}}`$ | `fp12_mul` | $`4 M_6 = 72M`$ | Karatsuba $`(d_0 + d_1 w)(e_0 + e_1 w) = (d_0 e_0 + v d_1 e_1) + \bigl((d_0+d_1)(e_0+e_1) - d_0 e_0 - d_1 e_1\bigr)w`$ | $`3 M_6 = 54M`$ |
| $`𝔽_{p^{12}}`$ | `fp12_sqr` | $`3 M_6`$ or $`2 S_6 + M_6`$ | Complex-style: $`m = d_0 d_1`$, $`r_0 = (d_0 + d_1)(d_0 + v d_1) - m - v m`$, $`r_1 = 2m`$ | $`2 M_6 = 36M`$ |
| $`𝔽_{p^{12}}`$ | `fp12_frobenius` | $O(\log p)$ muls | $`\bigl(\sum_{i=0}^5 g_i w^i\bigr)^{p^k} = \sum_{i=0}^5 g_i^{\sigma^k} \gamma_{k,i} w^i`$, $`\gamma_{k,i} = \xi^{i(p^k - 1)/6} \in 𝔽_{p^2}`$ ($\sigma = \text{conj}$ if $2 \nmid k$); pure conjugation $`d_0 - d_1 w`$ for $k = 6$ | $`5 M_2 = 15M`$ ($0M$ for $k=6$) |

#### Constant-Time $`𝔽_{p^2}`$ Square Root (`fp2_sqrt`, Adj–Rodríguez-Henríquez Algorithm 9)
Point decompression on $`G_2`$ and SVDW/SSWU hash-to-curve require square roots in $`𝔽_{p^2}`$ for $p \equiv 3 \pmod 4$ (where $p^2 \equiv 1 \pmod 8$, so single-power $(p^2 + 1)/4$ is **invalid**!). Let $`a_1 = a^{(p-3)/4}`$, $`\alpha = a_1^2 a = a^{(p-1)/2}`$, and $`x_0 = a_1 a = a^{(p+1)/4}`$:
```math
\sqrt{a} = \begin{cases} u \cdot x_0 & \text{if } \alpha = -1, \\ (1 + \alpha)^{(p-1)/2} x_0 & \text{if } \alpha \neq -1. \end{cases}
```
Because $\alpha = -1$ depends on the input (which is secret during hash-to-curve), `fp2_sqrt` evaluates **both** branches using 4-bit windowed public-exponent `fp2_exp`, selects the candidate via `ct_mask`, verifies $\text{root}^2 \stackrel{?}{=} a$, and zeroes non-residues branchlessly.

---

### 3.2 Lazy 768-Bit Unreduced Accumulation ($`\bmod\, pR`$ Arithmetic)

#### Stage I & II — Amortizing Montgomery Reductions Across the Tower
In the eager tower, an $`𝔽_{p^6}`$ multiplication performs $6 \times 3 = 18$ fused `fp_mul` calls: **18 raw $`384 \times 384 \to 768`$-bit products and 18 Montgomery reductions**. Yet the output of `fp6_mul` has only **6** $`𝔽_p`$ coefficients!

**Lazy reduction** (Aranha et al., *Faster Explicit Formulas for Computing Pairings over Ordinary Curves*, EUROCRYPT 2011) separates multiplication (`mulw`: $384 \times 384 \to 768$ bits) from reduction (`redcw`: $768 \to 384$ bits), performs all Karatsuba additions and subtractions at **double width (768 bits) modulo $`p \cdot R`$** ($R = 2^{384}$), and executes **one reduction per output limb**:
- `fp2_mul_lazy`: $3$ products $+ 2$ reductions (saves $1/3$ of reductions).
- `fp6_mul_lazy`: $18$ products $+ 6$ reductions (saves **$`2/3`$ of reductions**: 12 reductions eliminated!).
- `fp12_mul_sparse035w_lazy`: $39$ products $+ 12$ reductions (saves **$`27/39 \approx 69\%`$ of reductions**!).

#### Split Montgomery Reduction Theorem (`elips_fp_redcw_6`)
Let $`0 \le W < pR`$ be a 768-bit integer split into low and high 384-bit halves $`W = W_{\text{lo}} + W_{\text{hi}} R`$ ($`0 \le W_{\text{lo}} < R`$). Because $pR = p \cdot 2^{384}$ has **six zero low limbs**, Euclidean division by $R = 2^{384}$ gives:
```math
W < pR \iff W_{\text{hi}} \le p - 1.
```
Applying Montgomery reduction modulo $p$:
```math
\mathrm{REDC}(W) = W R^{-1} \equiv W_{\text{lo}} R^{-1} + W_{\text{hi}} \pmod p.
```
Running 6 rounds of $`m_i = T_0 n_0 \bmod 2^{64}`$, $`T \leftarrow (T + m_i p)/2^{64}`$ on $`W_{\text{lo}}`$ alone yields $`U = (W_{\text{lo}} + M p)/R`$ with $`M < R`$, so $`U < \frac{R + R p}{R} = p + 1 \implies U \le p`$. Adding $`W_{\text{hi}} \le p - 1`$ gives:
```math
0 \le U + W_{\text{hi}} \le 2p - 1 < 2p,
```
so a **single** conditional subtraction of $p$ lands cleanly in $`[0, p)`$! Furthermore, modulo $pR$, wide addition (`WADD`) and wide subtraction (`WSUB`) never need conditional adjustments on the low 6 limbs: only the upper 6 limbs add or subtract $p$ when a carry/borrow crosses bit 768.

#### Why Assembly Is Essential (and Why AArch64 Gains 3$`\times`$ More Than x86-64)
Written in portable C, 768-bit lazy reduction measures **22.5% slower** than the eager tower because function-call prologues and C carry extraction cost more than the saved reductions. Implemented as monolithic assembly kernels (`fp_lazy_*.S`, `fp2_mulx2_*.S`, `fp6_comb_x2_*.S`, `fp12_line_comb_x2_*.S`):
- On **x86-64** (15 GPRs), `WADD`/`WSUB` (`src/arith/wide_x86_64.h`) spill masked $p$ (`PM`) and scratch (`SC`) to the stack, yielding **-6.3% on `miller`** and **-8.3% on `gt_exp_ct`**.
- On **AArch64** (30 usable GPRs), `src/arith/wide_aarch64.h` pins all 6 limbs of $p$ permanently in `x23..x28` and holds both `hi[0..5]` (`x4..x9`) and `cand[0..5]` (`x10..x15`) in registers simultaneously with **zero per-op stack spills** across all 44 wide combinations—yielding **-18.1% on `miller`**, **-16.3% on `gt_exp_ct`**, and **-9.7% on full `pairing`** across 8 ABBA rounds on Apple M2 Max (re-measured in `PAIRING-PERFORMANCE.md`)!

---

### 3.3 The Rotated $(0,3,5) \cdot w \to (1,4,0)$ Sparse Miller Line Multiply (`fp12_mul_sparse035w`)

#### Stage II — Exploiting Storage Parity via Multiplication by $w$
Under the untwisting map of the M-type twist, $\Psi(x', y') = (x' w^{-2}, y' w^{-3})$, a chord or tangent line evaluated at $`P = (x_P, y_P) \in E(𝔽_p)`$ has non-zero coefficients only at powers $w^0, w^3, w^5$:
```math
\ell(P) = c_0 + c_3 w^3 + c_5 w^5, \qquad c_0, c_3, c_5 \in 𝔽_{p^2}.
```
In ELiPS's even/odd storage $`f = d_0 + d_1 w`$, this unrotated $(0, 3, 5)$ element splits **$`1 + 2`$**:
```math
L_0 = (c_0, 0, 0), \qquad L_1 = (0, c_3, c_5).
```
Multiplying $`(d_0 + d_1 w)(L_0 + L_1 w)`$ by Karatsuba requires:
- $`d_0 L_0`$: $`3\, M_2`$ (multiplying by $`(c_0, 0, 0)`$)
- $`d_1 L_1`$: $`6\, M_2`$ (or $`5\, M_2`$ with dependent Karatsuba)
- $`(d_0 + d_1)(L_0 + L_1)`$ where $`L_0 + L_1 = (c_0, c_3, c_5)`$ is **fully dense**: $`6\, M_2`$!
Total unrotated cost: **$`3 + 6 + 6 = 15\, M_2`$** (45 $`𝔽_p`$ products) and 52 wide combinations.

Now multiply the line $\ell(P)$ by $w$ (using $w^6 = \xi$):
```math
w \cdot \ell(P) = c_0 w + c_3 w^4 + \xi c_5.
```
In $`(d_0, d_1)`$ storage, $w \cdot \ell(P)$ splits **$`2 + 1`$**:
```math
L_0 = (\xi c_5,\; 0,\; c_3) = (A, 0, B), \qquad L_1 = (c_0,\; 0,\; 0) = (C, 0, 0)!
```
Look at the sum $`L_0 + L_1 = (A + C,\; 0,\; B) = (E, 0, B)`$: **its middle coefficient is still zero!**
Using the 5-independent-product sparse $`𝔽_{p^6}`$ kernel `fp6_mul_a0b` for $`(a_0 + a_1 v + a_2 v^2)(A + B v^2)`$:
```math
r_0 = a_0 A + \xi(a_1 B), \qquad r_1 = a_1 A + \xi(a_2 B), \qquad r_2 = (a_0 + a_2)(A + B) - a_0 A - a_2 B,
```
the entire $`𝔽_{p^{12}}`$ line update costs:
- $`t_0 = d_0 \cdot (A, 0, B)`$: **$`5\, M_2`$**
- $`t_1 = d_1 \cdot (C, 0, 0)`$: **$`3\, M_2`$**
- $`s = (d_0 + d_1) \cdot (E, 0, B)`$: **$`5\, M_2`$**

Total rotated cost: **$`5 + 3 + 5 = 13\, M_2`$** (39 $`𝔽_p`$ products, 12 reductions, 44 wide combinations)—saving 6 $`𝔽_p`$ multiplications and 8 wide 768-bit operations **on every single doubling and addition step of the Miller loop**, with **zero fixup**!

**Theorem (Why the Stray Factor $w^N$ Vanishes Identically in Final Exponentiation):**
Suppose the Miller loop accumulates $N$ line evaluations, returning $`w^N \cdot f_{\text{true}}`$. Because $`w^6 = \xi \in 𝔽_{p^2}^*`$, we have $w^{6(p^2 - 1)} = \xi^{p^2 - 1} = 1$, so $\mathrm{ord}(w) \mid 6(p^2 - 1)$. By minimality of the embedding degree $k = 12$, the prime $r$ divides $p^{12} - 1$ and does not divide $p^2 - 1$; and since $`r > 6`$, $\gcd(r, 6(p^2 - 1)) = 1$. Therefore $6(p^2 - 1)$ divides $\frac{p^{12} - 1}{r}$, whence
```math
\bigl(w^N\bigr)^{(p^{12} - 1)/r} = 1 \qquad \forall N \in ℤ.
```

```c
/* Stage IV (Eager & Lazy Rotated Line Multiply): src/arith/fpx.c */
static void fp12_mul_sparse035w_eager(fp6_t f0, fp6_t f1,
                                      const fp2_t c0, const fp2_t c3, const fp2_t c5)
{
    fp2_t A, B, C, E;
    fp6_t t0, t1, s, d, u;

    fp2_mul_xi(A, c5);                      /* L0 = (A, 0, B) = (xi*c5, 0, c3) */
    fp2_copy(B, c3);
    fp2_copy(C, c0);                        /* L1 = (C, 0, 0) = (c0, 0, 0)     */

    fp6_mul_a0b(t0, f0, A, B);              /* 5 Fp2 muls */
    fp2_mul(t1[0], f1[0], C);               /* 3 Fp2 muls */
    fp2_mul(t1[1], f1[1], C);
    fp2_mul(t1[2], f1[2], C);

    fp6_add(d, f0, f1);
    fp2_add(E, A, C);
    fp6_mul_a0b(s, d, E, B);                /* 5 Fp2 muls */
    fp6_sub(s, s, t0);
    fp6_sub(s, s, t1);

    fp6_mul_v(u, t1);
    fp6_add(f0, t0, u);                     /* f0' = t0 + v*t1 */
    fp6_copy(f1, s);                        /* f1' = s - t0 - t1 */
}
```

---

### 3.4 The 4-Level Bit-Reversed $`𝔽_{p^{16}}`$ Karatsuba Tower (`src/arith/fp16.c`)

#### Stage I $\to$ II — From 271M Flat Polynomials to an 81M / 54M Bit-Reversed Tower
In KSS16, `fp16_t` is publicly defined in the canonical power basis $`A = \sum_{i=0}^{15} a_i w^i \in 𝔽_p[w]/(w^{16} - 2)`$.
- **Flat schoolbook multiplication** (`tools/reference/kss16_ref.py:f16_mul`) requires $16^2 = 256$ base-field multiplications plus $15$ reductions ($271\text{M}$), and Frobenius-norm inversion (`f16_inv`) requires 15 full $`𝔽_{p^{16}}`$ multiplications ($\sim 4{,}080\text{M}$)!
- Observe instead that $w^{16} = 2$ factors naturally into a **4-level quadratic tower**:

  $`\displaystyle 𝔽_p \xrightarrow{u = w^8,\; u^2 = 2} 𝔽_{p^2} \xrightarrow{v = w^4,\; v^2 = u} 𝔽_{p^4} \xrightarrow{s = w^2,\; s^2 = v} 𝔽_{p^8} \xrightarrow{w^2 = s} 𝔽_{p^{16}}.`$

- **The Bit-Reversal Isomorphism:** Expanding the nested tower basis $((1, u), v \cdot (1, u)), \dots$ in powers of $w$:

  $`\displaystyle \text{Index } j = (b_3 b_2 b_1 b_0)_2 \text{ in tower storage corresponds to } w^{\mathrm{bitrev}_4(j)} = w^{(b_0 b_1 b_2 b_3)_2}!`$

  Specifically, the 16-element permutation $`\pi_4 = (0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15)`$ is an involution ($`\pi_4^{-1} = \pi_4`$) costing **zero arithmetic** (pure register/stack wiring), while transforming every operation into recursive $2 \times 2$ Karatsuba:

| $`𝔽_{p^{16}}`$ Operation | Flat Basis (`kss16_ref.py`) | 4-Level Bit-Reversed Tower (`src/arith/fp16.c`) | Speedup |
|---|---|---|---|
| `fp16_mul` | $256M$ | $3^4 = \mathbf{81M}$ | **$`3.16\times`$** |
| `fp16_mul_sparse_013` | $96M$ | $27M + 45M = \mathbf{72M}$ ($`c_0 + c_1 w + c_3 w^3`$, $`c_i \in 𝔽_{p^4}`$) | **$`1.33\times`$** |
| `fp16_sqr` | $256M$ | $2 \cdot 3^3 = \mathbf{54M}$ (2M Chung–Hasan at $`𝔽_{p^2}`$, 3-sqr Karatsuba above) | **$`4.74\times`$** |
| `fp16_sqr_cyc` ($`\mu_{p^8+1}`$) | $256M$ | $`2 S_8 = 2 \cdot 18M = \mathbf{36M}`$ ($A^2 - s B^2 = 1 \implies (2A^2 - 1) + 2AB w$) | **$`7.11\times`$** |
| `fp16_inv` | $\sim 4{,}080M + 1I$ | Tower norm descent $`𝔽_{p^{16}} \to 𝔽_{p^8} \to 𝔽_{p^4} \to 𝔽_{p^2} \to 𝔽_p`$: $\mathbf{134M + 1I}$ | **$`> 30\times`$** |

**Note on 2M $`𝔽_{p^2}`$ Squaring for $u^2 = +2$:** Unlike $u^2 = -1$ where $`(a_0 + a_1)(a_0 - a_1) = a_0^2 - a_1^2`$, here $`(a_0 + a_1 u)^2 = (a_0^2 + 2 a_1^2) + 2 a_0 a_1 u`$. Computing $`m = a_0 a_1`$ and $`s = (a_0 + a_1)(a_0 + 2 a_1)`$ gives $`s - 3m = a_0^2 + 3 a_0 a_1 + 2 a_1^2 - 3 a_0 a_1 = a_0^2 + 2 a_1^2`$ in **only $`2M`$**!

```python
# Stage III (Flat Textbook Oracle): tools/reference/kss16_ref.py
def f16_mul(a, b):
    t = [0] * 31
    for i in range(16):
        for j in range(16):
            t[i + j] = (t[i + j] + a[i] * b[j]) % P
    for k in range(30, 15, -1):
        t[k - 16] = (t[k - 16] + 2 * t[k]) % P
    return t[:16]
```

```c
/* Stage IV (2M Chung-Hasan Fp2 squaring & recursive Karatsuba macro): src/arith/fp16.c */
static inline void t2_sqr(t2_t *r, const t2_t *a)
{
    /* (a0 + a1 u)^2 = (a0^2 + 2 a1^2) + 2 a0 a1 u
     * Let m = a0*a1 and s = (a0 + a1)*(a0 + 2*a1) = a0^2 + 3*a0*a1 + 2*a1^2.
     * Then r0 = s - 3*m = a0^2 + 2*a1^2, r1 = 2*m: 2 Fp multiplications! */
    fp_t m, two_a1, s1, s2, three_m;
    fp_mul(m, a->c0, a->c1);
    fp_add(two_a1, a->c1, a->c1);
    fp_add(s1, a->c0, a->c1);
    fp_add(s2, a->c0, two_a1);
    fp_mul(s1, s1, s2);
    fp_add(r->c1, m, m);
    fp_add(three_m, r->c1, m);
    fp_sub(r->c0, s1, three_m);
}
```

---

## 4. Elliptic Curve Group Laws, Endomorphisms, GLV/GLS Ladders & Subgroup Tests

### 4.1 Coordinate Progression: Affine $\to$ Complete Homogeneous (RCB) $\to$ Unified Branchless Jacobian

#### Stage I — Affine Chord-and-Tangent Law (`tools/reference/elips_ref.py`)
On a short Weierstrass curve $E : y^2 = x^3 + ax + b$, adding $`P = (x_1, y_1)`$ and $`Q = (x_2, y_2)`$ requires a field inversion per operation ($`\lambda = \frac{y_2 - y_1}{x_2 - x_1}`$ for $P \neq \pm Q$, $`\lambda = \frac{3x_1^2 + a}{2y_1}`$ for $P = Q$, $`x_3 = \lambda^2 - x_1 - x_2`$, $`y_3 = \lambda(x_1 - x_3) - y_1`$), plus explicit branches for $𝒪$, $P = Q$, and $P = -Q$. Since `fp_inv` costs dozens of multiplications, affine coordinates are unusable inside scalar ladders or Miller loops.

#### Stage II(a) — Renes–Costello–Batina Complete Homogeneous Projective Coordinates (`homog_add`)
Embedding $(x, y) = (X/Z, Y/Z)$ on $Y^2 Z = X^3 + b Z^3$ ($`𝒪 = (0 : 1 : 0)`$), Algorithm 7 of Renes–Costello–Batina (*ePrint 2015/1060*) evaluates $P + Q$ in **$`12M + 2M_{\text{const}}`$** with **zero exceptions** across all input pairs $(P, Q) \in E \times E$. ELiPS retains `homog_add` inside `src/pairing/miller.c` because the Miller loop's combined doubling-and-line step (`dbl_line`) achieves $`4M_2 + 6S_2`$ natively in homogeneous coordinates.

#### Stage II(b) — Unified Branchless Jacobian Coordinates (`src/arith/ec_jacobian.h`)
For general curve arithmetic (`ep_t` on $`E(𝔽_p)`$ and `ep2_t` on $`E'(𝔽_{p^2})`$, $a = 0$), ELiPS uses **Jacobian coordinates** $(X : Y : Z)$ representing $(x, y) = (X/Z^2, Y/Z^3)$ on $Y^2 = X^3 + b Z^6$, with $𝒪$ uniquely characterized by $Z = 0$:

1. **Dedicated Exception-Free Doubling (`dbl-2009-l`, $2M + 5S$):**

   $`\displaystyle A = X^2,\quad B = Y^2,\quad C = B^2,\quad D = 2\bigl((X + B)^2 - A - C\bigr) = 4 X Y^2,\quad E = 3A,\quad F = E^2,`$

   $`\displaystyle X_3 = F - 2D = 9X^4 - 8 X Y^2, \qquad Y_3 = E(D - X_3) - 8C, \qquad Z_3 = 2 Y Z.`$

   **Proof of Exception-Freedom on Untrusted Inputs:**
   - At $𝒪$ ($Z = 0$): $`Z_3 = 2 Y \cdot 0 = 0`$, preserving $𝒪$.
   - At 2-torsion ($Y = 0$): $`Z_3 = 2 \cdot 0 \cdot Z = 0`$, returning $`𝒪 = [2]P`$ cleanly without checking $Y = 0$.

2. **Unified Branchless Addition (`13M + 5S`):**
   Standard Jacobian chord addition ($`U_1 = X_1 Z_2^2`$, $`U_2 = X_2 Z_1^2`$, $`S_1 = Y_1 Z_2^3`$, $`S_2 = Y_2 Z_1^3`$, $`H = U_2 - U_1`$, $`R = S_2 - S_1`$) degenerates to $(0 : 0 : 0)$ when $P = Q$ ($H = R = 0$). Because `ep_add` and `ep2_add` are reachable on untrusted attacker-supplied points, `ec_jacobian.h` computes the doubling tangent tuple

   $`\displaystyle (H_{\text{dbl}}, R_{\text{dbl}}, \Sigma_{\text{dbl}}, U_{\text{dbl}}, S_{\text{dbl}}, Z_{\text{dbl}}) = (2Y_1,\; 3X_1^2,\; 2X_1,\; X_1,\; Y_1,\; Z_1)`$

   alongside the chord tuple $`(H,\; R,\; U_1 + U_2,\; U_1,\; S_1,\; Z_1 Z_2)`$ and selects under `is_dbl = ct_mask(0 - (is_zero(H) & is_zero(R)))`:
   - **$`P = Q`$ ($H = 0, R = 0$):** Selects the tangent tuple, producing $`Z_3 = 2 Y_1 Z_1`$, $`X_3 = 9X_1^4 - 8 X_1 Y_1^2`$, $`Y_3 = 3X_1^2(4 X_1 Y_1^2 - X_3) - 8Y_1^4`$ — reproducing `dbl-2009-l` identically!
   - **$`P = -Q`$ ($H = 0, R \neq 0$):** Keeps the chord tuple, giving $`Z_3 = H Z_1 Z_2 = 0`$ ($𝒪$).
   - **$`P = 𝒪`$ or $Q = 𝒪$:** Two trailing `ct_mask`-protected selects (`p2inf`, `p1inf`) return the other operand.

> [!TIP]
> **Why Jacobian Wins More on $`G_2`$ Than $`G_1`$:** Over $`𝔽_p`$, $S = M$, so `dbl-2009-l` costs $7M$ (vs. $9M$ homogeneous) while unified `add` costs $18M$ (vs. $14M$ RCB) — winning whenever doubling-to-addition ratio exceeds $2:1$. Over $`𝔽_{p^2}`$, complex squaring gives $`S_2 = \frac{2}{3} M_2`$, so `dbl-2009-l` costs only $`2 + \frac{10}{3} = 5.33\, M_2`$ and wins across every $`G_2`$ ladder and subgroup check.

---

### 4.2 Efficiently Computable Curve Endomorphisms ($\phi$, $\psi$, and $\tilde{\pi}$)

1. **Complex Multiplication Endomorphism $\phi$ on $`E(𝔽_p)`$ ($j = 0$, BLS12 & BN):**
   Since $3 \mid (p - 1)$, $`𝔽_p^*`$ contains a primitive cube root of unity $\beta$ ($\beta^2 + \beta + 1 \equiv 0 \pmod p$). The map

   $`\displaystyle \phi : E(𝔽_p) \to E(𝔽_p), \qquad \phi(x, y) = (\beta x, y) \quad (\text{in Jacobian: } (\beta X : Y : Z), \text{ costing } \mathbf{1M})`$

   is an $`𝔽_p`$-rational endomorphism satisfying $`\phi^2 + \phi + [1] = 0`$. On the prime-order subgroup $`G_1`$, $`\phi(P) = [\lambda]P`$ where $\lambda^2 + \lambda + 1 \equiv 0 \pmod r$:
   - **BLS12:** $\lambda \equiv -x^2 \pmod r$, since $(-x^2)^2 + (-x^2) + 1 = x^4 - x^2 + 1 = r \equiv 0 \pmod r$.
   - **BN:** $\lambda = 36x^3 + 18x^2 + 6x + 1$.

2. **Untwist-Frobenius-Twist Endomorphism $\psi$ on $`E'(𝔽_{p^2})`$ (BLS12 & BN):**
   Conjugating the $`𝔽_{p^{12}}`$ Frobenius $`\pi_p(x, y) = (x^p, y^p)`$ by the untwisting isomorphism $\Psi(x', y') = (x' w^{-2}, y' w^{-3})$ defines an $`𝔽_p`$-linear endomorphism $`\psi = \Psi^{-1} \circ \pi_p \circ \Psi : E'(𝔽_{p^2}) \to E'(𝔽_{p^2})`$:

   $`\displaystyle \psi(x', y') = \bigl(\overline{x'} \cdot w^{2(1 - p)},\; \overline{y'} \cdot w^{3(1 - p)}\bigr) = \bigl(\overline{x'} \cdot \xi^{-(p-1)/3},\; \overline{y'} \cdot \xi^{-(p-1)/2}\bigr) = (\overline{x'} \cdot \texttt{PSI\_X},\; \overline{y'} \cdot \texttt{PSI\_Y}),`$

   costing **1 conjugation + $`2\, M_2 = 6M`$** in Jacobian coordinates ($`(\overline{X}\cdot\texttt{PSI\_X} : \overline{Y}\cdot\texttt{PSI\_Y} : \overline{Z})`$)! Because $\Psi$ is an isomorphism onto a $`\pi_p`$-stable subgroup, $\psi$ satisfies $`\psi^2 - [t]\psi + [p] = 0`$ on all of $`E'(\overline{𝔽_p})`$, and on $`G_2 = \Psi^{-1}(\ker(\pi_p - [p]))`$:

   $`\displaystyle \psi(Q) = [p \bmod r]Q = \begin{cases} [x]Q & \text{on BLS12 } (p \equiv x \pmod r), \\ [6x^2]Q & \text{on BN } (p \equiv 6x^2 \pmod r). \end{cases}`$

3. **Skew-Frobenius $\tilde{\pi}$ on $`E'(𝔽_{p^4})`$ (KSS16):**
   With $\psi(x', y') = (x' w^2, y' w^3)$ ($w^{16} = 2, v = w^4, p \equiv 13 \pmod{16}$, write $p = 16q + 13$), we have $(w^2)^p = 2^{2q+1} v^2 w^2$ and $(w^3)^p = 2^{3q+2} v w^3$, so $`\tilde{\pi} = \psi^{-1} \circ \pi_p \circ \psi`$ acts on $`E'(𝔽_{p^4})`$ via:

   $`\displaystyle \tilde{\pi}(x', y') = \bigl(x'^p \cdot (2^{2q+1} v^2),\; y'^p \cdot (2^{3q+2} v)\bigr), \qquad \tilde{\pi}|_{E'(𝔽_{p^4})[r]} = [p \bmod r].`$

---

### 4.3 Constant-Time GLV & GLS Scalar Multiplication (`ec.c`, `glv_scalar.h`)

Given a secret scalar $`k \in ℤ_{\ge 0}`$ (e.g., a BLS signing key), ELiPS first reduces $k \bmod r$ via constant-time `glv_divrem` (an unbranched MSB-first shift-and-subtract divider protected by `ct_mask`), then decomposes $k$ using Gallant–Lambert–Vanstone (GLV) on $`G_1`$ and Galbraith–Lin–Scott (GLS) on $`G_2`$:

| Curve & Group | Endomorphism Eigenvalue | Scalar Decomposition | Sub-Scalar Bit-Length | Table & Ladder Schedule |
|---|---|---|---|---|
| **BLS12 $`G_1`$** | $`\phi(P) = [-x^2]P`$ | Base-$`x^2`$ division: $`k = e_0 + e_1 x^2 \implies [e_0]P + [e_1](-\phi(P))`$ | $128$ bits (381) / $155$ bits (461) vs. $255$ / $308$ | 2-bit $\times$ 2-stream = 16-entry table (`glv_ladder2`, 64 dbl steps!) |
| **BN-462 $`G_1`$** | $`\phi(P) = [\lambda]P`$ ($`348`$-bit $\lambda$) | 2D Lagrange–Gauss reduced basis + Babai rounding | $\le 230$ bits (signed) vs. $462$ | Branchless sign-flip into `glv_ladder2` (116 2-bit steps) |
| **BLS12 $`G_2`$** | $`\psi(Q) = [x]Q`$ | 4D base-$`\lvert x \rvert`$ radix: $`k = \sum_{j=0}^3 d_j \lvert x \rvert^j`$, $`P_j = (\mathrm{sgn}(x)\psi)^j(Q)`$ | $64$ bits (381) / $78$ bits (461) vs. $255$ / $308$ | 1-bit $\times$ 4-stream = 16-entry subset-sum table (64 steps!) |
| **BN-462 $`G_2`$** | $`\psi(Q) = [6x^2]Q`$ | Base-$`6x^2`$ division: $`k = e_0 + e_1(6x^2)`$ | $231$ bits vs. $462$ | 2-bit $\times$ 2-stream = 16-entry table (`glv_ladder2`) |

#### Exact Derivation of BN $`G_1`$ Lattice Reduction & Babai Rounding (`tools/reference/glv_ref.py`)
On BN curves, $\lambda = 36x^3 + 18x^2 + 6x + 1$ has degree $3$ in $x$ ($`\approx \frac{3}{4}\log_2 r = 348`$ bits), so simple radix division fails. Instead, consider the rank-2 kernel lattice
```math
ℒ = \{(z_1, z_2) \in ℤ^2 : z_1 + z_2 \lambda \equiv 0 \pmod r\}, \qquad \det(ℒ) = r.
```
Symbolic Lagrange–Gauss reduction yields the exact short basis:
```math
v_1 = (-a,\; c), \quad v_2 = (-d,\; -a), \qquad a = 2x + 1,\quad c = 6x^2 + 2x,\quad d = a + c = 6x^2 + 4x + 1,
```
satisfying $`\det\begin{pmatrix} -a & c \\ -d & -a \end{pmatrix} = a^2 + cd = (2x+1)^2 + (6x^2+2x)(6x^2+4x+1) = 36x^4 + 36x^3 + 18x^2 + 6x + 1 = r`$ **identically**! Solving $`(k, 0) = \beta_1 v_1 + \beta_2 v_2`$ over $ℚ$ via Cramer's rule gives:
```math
\begin{pmatrix} -a & -d \\ c & -a \end{pmatrix}^{-1} \begin{pmatrix} k \\ 0 \end{pmatrix} = \frac{1}{a^2 + cd} \begin{pmatrix} -a & d \\ -c & -a \end{pmatrix} \begin{pmatrix} k \\ 0 \end{pmatrix} = \begin{pmatrix} -ka/r \\ -kc/r \end{pmatrix}.
```
Setting non-negative integer rounded quotients $`q_1 = \mathrm{round}(ka / r) = \lfloor(2ka + r)/(2r)\rfloor`$ and $`q_2 = \mathrm{round}(kc / r) = \lfloor(2kc + r)/(2r)\rfloor`$, subtracting $`(-q_1)v_1 + (-q_2)v_2 = (q_1 a + q_2 d,\; -q_1 c + q_2 a)`$ from $(k, 0)$ yields:
```math
k_1 = k - q_1 a - q_2 d, \qquad k_2 = q_1 c - q_2 a \quad \implies \quad k_1 + k_2 \lambda \equiv k \pmod r,
```
with componentwise $`L_\infty`$ Babai bound $`\max(|k_1|, |k_2|) \le \frac{a + d}{2} = 3x^2 + 3x + 1`$ ($231$ bits, strictly half of $462$ bits).

```python
# Stage III: tools/reference/glv_ref.py
def rdiv(a, b):
    return (2 * a + b) // (2 * b)   # Exact integer round(a / b)

def decompose(cv, k):
    if cv.family == "bn":
        a, c = 2 * cv.X + 1, 6 * cv.X * cv.X + 2 * cv.X
        d = a + c
        q1, q2 = rdiv(k * a, cv.r), rdiv(k * c, cv.r)
        return k - q1 * a - q2 * d, q1 * c - q2 * a
    b = cv.X * cv.X                 # BLS12: lambda = -x^2 mod r
    return k % b, -(k // b)
```

---

### 4.4 Exact Endomorphism Subgroup Membership Tests

Accepting a point outside $`G_1`$ or $`G_2`$ enables small-subgroup / invalid-curve attacks. Naive validation computes $`[r]P \stackrel{?}{=} 𝒪`$ (a full 255–462-bit scalar multiplication). ELiPS replaces every subgroup check with a short endomorphism kernel test backed by a proved exactness theorem (`tools/reference/subgroup_ref.py`).

**Theorem (Endomorphism Kernel Exactness — Scott 2021; El Housni–Guillevic–Piellard 2022; Dai et al. 2022):**
Let $𝒜$ be a finite abelian curve group of order $n = h \cdot r$ with $\gcd(h, r) = 1$, $`G = 𝒜[r]`$, and $ℰ \in \mathrm{End}(𝒜)$ an endomorphism satisfying $P(ℰ) = 0$ for $`P(T) \in ℤ[T]`$, such that $`ℰ|_G = [m]`$. Then
```math
\ker(ℰ - [m]) = G \quad \Longleftarrow \quad \gcd\bigl(h,\; P(m)\bigr) = 1.
```
*Proof:* Clearly $`G \subseteq \ker(ℰ - [m])`$. Conversely, if $`\ker(ℰ - [m]) \supsetneq G`$, Cauchy's theorem yields a point $`T \in \ker(ℰ - [m])`$ of prime order $\ell \mid h$. Then $`ℰ(T) = [m]T \implies [0] = P(ℰ)(T) = [P(m)]T \implies \ell \mid P(m)`$, contradicting $\gcd(h, P(m)) = 1$. $\blacksquare$

Applying this theorem across every group in ELiPS:

1. **BN $`G_1`$ (`ep_in_subgroup`):** $`h_1 = 1 \implies E(𝔽_p) = G_1`$; checking $Y^2 = X^3 - 4Z^6$ is already exact ($0.4\text{ µs}$).
2. **BLS12 $`G_1`$ (`ep_in_subgroup`):** $ℰ = \phi$, $P(T) = T^2 + T + 1$, $m = -x^2$. Then

   $`\displaystyle P(-x^2) = x^4 - x^2 + 1 = r!`$

   Since $`\gcd(h_1, r) = 1`$, **$`\phi(P) = [-x^2]P`$ is unconditionally exact for every BLS12 curve** (evaluated as two $`|x|`$-bit public ladders).
3. **BLS12 & BN $`G_2`$ (`ep2_in_subgroup`):** $ℰ = \psi$, $P(T) = T^2 - tT + p$, $m = x$ (BLS12) or $m = 6x^2$ (BN). `gen_params.py` verifies $`\gcd(h_2, m^2 - tm + p) = 1`$, so $`\psi(Q) \stackrel{?}{=} [m]Q`$ is exact ($`64`$-bit ladder on BLS12-381: $45\text{ µs}$).
4. **KSS16 $`G_2`$ (`kss16_g2_in_subgroup` — 35-Bit Relation + $`𝔽_{p^4}`$ 2-Descent Halving Test):**
   On KSS16, $x + p - 2p^5 \equiv 0 \pmod r$ gives the 35-bit endomorphism test $`[x]Q' + \tilde{\pi}(Q') \stackrel{?}{=} [2]\tilde{\pi}^5(Q')`$. Computing the resultant of $x + T - 2T^5$ with $`\chi_{\tilde{\pi}}`$ against $`h_4 = (p^4 + 1 + s_4)/r`$ yields $`\gcd = \mathbf{2}`$!
   - Why $`\gcd = 2`$? Because $`E'(𝔽_{p^4}) : y'^2 = x'(x'^2 + v^{-1})`$ has $`E'(𝔽_{p^4})[2] = \{𝒪,\; T_2 = (0, 0)\}`$ (since $-v^{-1}$ is non-square in $`𝔽_{p^4}`$), and $`\tilde{\pi}(T_2) = (0, 0) = T_2`$, while $x$ is odd, so $`[x]T_2 + T_2 = [x + 1]T_2 = 𝒪 = [2]T_2`$! Thus $`\ker([x] + \tilde{\pi} - [2]\tilde{\pi}^5) = G_2 \oplus \langle T_2 \rangle`$ (order $2r$).
   - **Closing the 2-Torsion Coset via 2-Descent (`is_2divisible`):** Because $`v_2(\#E'(𝔽_{p^4})) = 1`$ ($`h_4 \equiv 2 \pmod 4`$), $`E'(𝔽_{p^4})`$ has **no 4-torsion**, so $`G_2 \subset 2E'(𝔽_{p^4})`$ whereas the coset $`T_2 + G_2`$ is disjoint from $`2E'(𝔽_{p^4})`$. By classical 2-descent on $y^2 = x^3 + Ax$ with $`E'[2] = \{𝒪, (0,0)\}`$, the 2-Selmer homomorphism $`Q' = (x', y') \mapsto x' \bmod (𝔽_{p^4}^*)^2`$ characterizes halves: for $`Q' \neq 𝒪, T_2`$,

     $`\displaystyle Q' \in 2E'(𝔽_{p^4}) \iff x' \in (𝔽_{p^4}^*)^2 \iff (x')^{(p^4 - 1)/2} = 1 \iff N_{𝔽_{p^4}/𝔽_p}(x')^{(p - 1)/2} \equiv 1 \pmod p!`$

     Testing $x' \neq 0$ and $`\bigl(\frac{N_{𝔽_{p^4}/𝔽_p}(x')}{p}\bigr) = +1`$ costs one $`𝔽_p`$ Legendre exponentiation and rejects both $`T_2`$ and every order-$`2r`$ point in $`T_2 + G_2`$!

---

Continued in [MATHEMATICS-PART-2.md](MATHEMATICS-PART-2.md): Sections 5 to 7.
