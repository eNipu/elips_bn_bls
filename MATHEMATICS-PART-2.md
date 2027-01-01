# The Mathematics and Progressive Implementation of ELiPS, Part 2

Sections 5 to 7. Sections 1 to 4 and the reader's guide are in [MATHEMATICS.md](MATHEMATICS.md).

---

## 5. Bilinear Pairings: Miller Loops, Multi-Pairing, Precomputation & Final Exponentiation

### 5.1 Divisor Calculus & Miller's Recurrence

For $`Q \in E(\mathbb{F}_{p^k})`$ and $`m \in \mathbb{Z}_{\ge 1}`$, a **Miller function** $`f_{m, Q} \in \mathbb{F}_{p^k}(E)^*`$ is a rational function normalized by its principal divisor:
```math
\mathrm{div}(f_{m, Q}) = m(Q) - ([m]Q) - (m - 1)(\mathcal{O}).
```
Let $`\ell_{A, B}(P) = 0`$ be the line through $A$ and $B$ (tangent when $A = B$) and $`v_{A+B}(P) = x_P - x_{A+B} = 0`$ the vertical line through $A + B$, whose divisor quotient is:
```math
\mathrm{div}\!\left(\frac{\ell_{A, B}}{v_{A + B}}\right) = (A) + (B) - (A + B) - (\mathcal{O}).
```
Adding divisors immediately proves **Miller's addition-chain recurrence**:
```math
f_{1, Q} = 1, \qquad f_{a + b, Q} = f_{a, Q} \cdot f_{b, Q} \cdot \frac{\ell_{[a]Q, [b]Q}}{v_{[a + b]Q}}, \qquad f_{-a, Q} = \bigl(f_{a, Q} \cdot v_{[a]Q}\bigr)^{-1}.
```

#### Why Denominators $`v_T(P)`$ and Subfield Scalings Vanish ($k \ge 12$, Even)
For $`P = (x_P, y_P) \in G_1 = E(\mathbb{F}_p)[r]`$ and $`T \in \Psi(E'(\mathbb{F}_{p^{k/d}}))`$:
- On BLS12/BN ($k = 12, d = 6$), $`x_T = x'_T w^{-2}`$, so $`w^2 v_T(P) = x_P w^2 - x'_T`$ lies in the proper subfield $`\mathbb{F}_{p^6} = \mathbb{F}_{p^2}[w^2]`$ (degree 6), and any clearing factor $`c \in \mathbb{F}_{p^2}^*`$ lies in $`\mathbb{F}_{p^2}`$!
- On KSS16 ($k = 16, d = 4$), $`x_T = x'_T w^2 \in \mathbb{F}_{p^8}`$ ($`w^2 = s \in \mathbb{F}_{p^8}`$), so $`v_T(P) = x_P - x'_T w^2 \in \mathbb{F}_{p^8}^*`$ and any clearing factor $`c \in \mathbb{F}_{p^4}^*`$ lies in $`\mathbb{F}_{p^8}^*`$!

Since $(p^{k/2} - 1)$ divides $\frac{p^k - 1}{r}$ (because $`r \mid \Phi_k(p) \mid (p^{k/2} + 1)`$), raising to $\frac{p^k - 1}{r}$ maps **every** element of $`\mathbb{F}_{p^{k/2}}^*`$ to $`1`$! Thus all vertical lines $`v_T(P)`$ and all projective denominator-clearing scalars drop out of the Miller loop completely.

---

### 5.2 Homogeneous Projective Tangent & Chord Lines (`4M_2 + 6S_2` Doubling)

#### BLS12 & BN (`src/pairing/miller.c`)
Let $`T = (X : Y : Z) \in E'(\mathbb{F}_{p^2})`$ in homogeneous projective coordinates ($x' = X/Z, y' = Y/Z$) on $Y^2 Z = X^3 + b' Z^3$ ($b' = b\xi$). Untwisting gives $`(x_T, y_T) = \bigl(\frac{X}{Z} w^{-2},\; \frac{Y}{Z} w^{-3}\bigr)`$, and tangent slope $`\lambda_{\text{untwist}} = \frac{3 x_T^2}{2 y_T} = \frac{3 X^2}{2 Y Z} w^{-1}`$. Evaluating $`\ell_{T, T}(P) = y_P - y_T - \lambda_{\text{untwist}}(x_P - x_T)`$ and using $w^{-1} = \xi^{-1} w^5, w^{-3} = \xi^{-1} w^3$:
```math
\ell_{T, T}(P) = y_P + \frac{3X^3 - 2 Y^2 Z}{2 Y Z^2 \xi} w^3 - \frac{3 X^2 x_P}{2 Y Z \xi} w^5.
```
1. **Extra $`Z`$-Scaling & Curve-Equation $X^3$ Elimination:** Multiply through by $`2 Y Z \xi \in \mathbb{F}_{p^2}^*`$, and substitute $X^3 = Y^2 Z - b' Z^3$ from the curve equation into the $w^3$ numerator:

   $`\displaystyle \frac{3X^3 - 2 Y^2 Z}{Z} = \frac{3(Y^2 Z - b' Z^3) - 2 Y^2 Z}{Z} = Y^2 - 3b' Z^2!`$

   This eliminates $X^3$ completely, leaving:

   $`\displaystyle c_0 = \xi (2 Y Z) y_P, \qquad c_3 = Y^2 - 3b' Z^2, \qquad c_5 = -3X^2 x_P.`$

2. **Squaring-Based Doubling ($`4M_2 + 6S_2`$):** Computing $B = Y^2, C = Z^2, J = X^2, H = (Y + Z)^2 - B - C = 2YZ, E = 3b' C, F = 3E = 9b' Z^2$ shares all intermediates with the dedicated homogeneous doubling:

   $`\displaystyle X_3 = 2XY(B - F), \qquad Y_3 = (B + F)^2 - 12 E^2, \qquad Z_3 = 4 B H = 8 Y^3 Z.`$

3. **Proof that $Z \neq 0$ and $Y \neq 0$ Throughout the NAF Miller Loop:** At every step, $`T = [v]Q`$ where $v$ is the value of a non-empty leading prefix of `ELIPS_LOOP` (a Non-Adjacent Form with digits in $`\{-1, 0, 1\}`$, no adjacent non-zeros, and leading digit $\pm 1$). For any $`(k+1)`$-digit NAF prefix, $`|v| \ge 2^k - \sum_{j \ge 1} 2^{k - 2j} > \frac{2}{3} 2^k > 0`$, and $|v| \le |6x+2| \ll r$. Since $`Q \in G_2 \setminus \{\mathcal{O}\}`$ has odd prime order $r$, $\gcd(v, r) = 1$, so $`T = [v]Q`$ is neither $\mathcal{O}$ ($Z = 0$) nor 2-torsion ($Y = 0$).
4. **Mixed Chord Line (`add_line`):** With affine $`Q = (x'_Q, y'_Q)`$, $`H = x'_Q Z - X`$, $`R = y'_Q Z - Y`$, clearing by $`\xi H Z \in \mathbb{F}_{p^2}^*`$ gives:

   $`\displaystyle c_0 = \xi H Z y_P, \qquad c_3 = R X - Y H, \qquad c_5 = -R Z x_P.`$

#### KSS16 Homogeneous Projective $(0, 1, 3)$ Lines (`src/pairing/kss16_pairing.c`)
On $`E'(\mathbb{F}_{p^4}) : Y^2 Z = X^3 + v^{-1} X Z^2`$ embedded via $\psi(x', y') = (x' w^2, y' w^3)$:
- **Tangent line (`dbl_line_kss16`):** Clearing $`\ell_{\psi(T), \psi(T)}(P)`$ by $`2 Y Z^2 \in \mathbb{F}_{p^4}^*`$ and using $3X^3 + v^{-1} X Z^2 - 2 Y^2 Z = X^3 - v^{-1} X Z^2$ yields sparse powers $(1, w, w^3)$ over $`\mathbb{F}_{p^4}`$:

  $`\displaystyle c_0 = (2 Y Z^2) y_P, \qquad c_1 = -(3X^2 + v^{-1} Z^2) Z x_P, \qquad c_3 = X^3 - v^{-1} X Z^2,`$

  multiplied into the $`\mathbb{F}_{p^{16}}`$ accumulator via 72M `fp16_mul_sparse_013`.

---

### 5.3 Optimal Ate Pairings Across All Three Families & The Tate $R = -P$ Edge Case

By Vercauteren's Theorem (*Optimal Pairings*, IEEE Trans. Inf. Theory 2010), for any integer polynomial $`h(Z) = \sum_{i=0}^{d} c_i Z^i \in \mathbb{Z}[Z]`$ satisfying $h(p) \equiv 0 \pmod r$ (with $h(p) = m \cdot r$, $r \nmid m$), the function built from Miller loops $`f_{c_i, Q}`$ and Frobenius lines defines a bilinear pairing on $`G_1 \times G_2`$ (non-degenerate whenever $m \not\equiv 0$ times the trace-form obstruction, verified directly by $`e(G_1, G_2) \neq 1`$).

| Curve Family | Congruence $h(p) \equiv 0 \pmod r$ | Loop Length | Post-Loop Frobenius Correction Lines |
|---|---|---|---|
| **BLS12** | $p - x \equiv 0 \pmod r$ | $\lvert x\rvert$: $64$ bits (381) / $77$ bits (461) | None (conjugate $f$ if $`x < 0`$, or seed $T = -Q$) |
| **BN** | $(6x + 2) + p - p^2 + p^3 \equiv 0 \pmod r$ | $6x + 2$: $117$ bits (BN-462) | $`\ell_{[6x+2]Q,\; \psi(Q)}(P) \cdot \ell_{[6x+2]Q + \psi(Q),\; -\psi^2(Q)}(P)`$ |
| **KSS16 (Plain Ate)** | $p - (t - 1) \equiv 0 \pmod r$ | $t - 1$: $170$ bits | None |
| **KSS16 (Optimal Ate)** | $x + p - 2p^5 \equiv 0 \pmod r$ | $x$: **$`35`$ bits** ($3.5\times$ faster!) | $`f_{2, \tilde{\pi}^5(Q')}(P)^{-1} \cdot \ell_{[x]Q',\; \tilde{\pi}(Q')}(P)`$ |

#### Proof of KSS16's 35-Bit Optimal Ate Identity $x + p - 2p^5 \equiv 0 \pmod r$
In $`\mathbb{Q}[x]`$ modulo $r(x) = (x^8 + 48x^4 + 625)/61250$ (whose roots satisfy $(x^4 + 24)^2 = -49 \implies x^4 \equiv -24 \pm 7\sqrt{-1}$, or directly by polynomial division in $`\mathbb{Q}[x]`$):
1. Note first that $`\#E(\mathbb{F}_p) = p + 1 - t \equiv 0 \pmod r \implies p \equiv t - 1 = \frac{2x^5 + 41x}{35} \pmod r`$.
2. Evaluating $`x + p(x) - 2\, p(x)^5`$ modulo $r(x)$ (asserted identically at generation time in `tools/reference/gen_kss16_params.py` line 156: `assert (X + P - 2 * (P ** 5)) % R == 0`) yields exact remainder $`0`$! Because $\varphi(16) = 8$ and $r \approx 2^{263}$, Minkowski's lattice bound gives $r^{1/8} \approx 2^{32.9}$, so $(1, 1, 0, 0, 0, -2, 0, 0) \leftrightarrow x + p - 2p^5$ ($35$ bits) reaches the theoretical minimum of Vercauteren's 8-dimensional lattice!
3. Writing $`m_{\text{opt}} = \frac{x + p - 2p^5}{r}`$ and $`m_{\text{ate}} = \frac{(t - 1)^{16} - 1}{r}`$ (or directly tracking Vercauteren's divisor exponent ratio), `kss16_pairing_test.c` verifies the exact algebraic power relation:

   $`\displaystyle e_{\text{opt}}(P, Q) = e_{\text{ate}}(P, Q)^{\texttt{ELIPS\_OPT\_ATE\_RATIO}}`$

   where $`\texttt{ELIPS\_OPT\_ATE\_RATIO} = \bigl(x + 1 - 2(5 p^4)\bigr) \cdot \dots`$ is precomputed modulo $r$ in `include/elips/kss16_params.h`.

#### The Reduced Tate Pairing $R = -P$ Final-Bit Edge Case (`kss16_tate_pairing`)
In the reduced Tate pairing $`e_{\text{Tate}}(P, Q) = f_{r, P}(\psi(Q))^{(p^{16}-1)/r}`$, $`P \in E(\mathbb{F}_p)[r]`$ is the moving point and $m = r$ is **odd** ($`r_0 = 1`$). On the final bit $i = 0$ of Miller's loop, after doubling, the accumulator point is $`R = [r - 1]P = -P = (x_P, -y_P)`$!
Then the final addition step adds $R + P = (-P) + P = \mathcal{O}$:
- Here $`\Delta x = x_P - x_R = 0`$ and $`\Delta y = y_P - (-y_P) = 2y_P \neq 0`$, so $`\ell_{-P, P}(\psi(Q))`$ is the **vertical line** $`x_{\psi(Q)} - x_P = x'_Q w^2 - x_P`$, while $`v_{\mathcal{O}} = 1`$. Because $w^{p^8} = -w$, the $`p^8`$-Frobenius fixes $w^2$, so $`(x'_Q w^2 - x_P)^{p^8} = x'_Q w^2 - x_P`$: the line value lies in $`\mathbb{F}_{p^8}^*`$ (non-zero, since $`x'_Q \neq 0`$ for $Q'$ of odd order $r$), and like every vertical line in Section 5.1 it is mapped to $1$ by the final exponentiation.
- Dividing blindly by $\Delta x = 0$ destroys bilinearity: with $0^{-1}$ computed as $0$, a wrong line value outside $`\mathbb{F}_{p^8}`$ enters $f$. Skipping this last step instead would change only the unreduced Miller value, not the reduced pairing. Both `tools/reference/kss16_ref.py` and `src/pairing/kss16_pairing.c` handle $\Delta x = 0, \Delta y \neq 0$ explicitly by multiplying $`f \leftarrow f \cdot (x_{\psi(Q)} - x_P)`$, which keeps $f$ equal to the textbook $`f_{r, P}(\psi(Q))`$.

---

### 5.4 Shared-Squaring Multi-Pairing & Costello–Stebila Precomputation

1. **Multi-Pairing (`elips_pairing_multi`, `src/pairing/miller.c`):**
   Evaluating $`\prod_{j=1}^{n} e(P_j, Q_j)`$ (e.g., $n = 2$ for single BLS verification, $`n > 2`$ for aggregate verification over distinct messages) exploits two homomorphisms:
   - **Shared Final Exponentiation:** $x \mapsto x^{(p^{12}-1)/r}$ is a group homomorphism on $`\mathbb{F}_{p^{12}}^*`$, so $`\mathrm{FE}\!\bigl(\prod_{j=1}^n f_j\bigr) = \prod_{j=1}^n \mathrm{FE}(f_j)`$, eliminating **$`n - 1`$ final exponentiations** for arbitrary $n$.
   - **Shared Miller Squarings:** Inside each chunk of $`m \le \texttt{ELIPS\_MULTI\_CHUNK} = 8`$ pairs (`miller_chunk`), all $m$ line evaluations multiply into a **single** $`\mathbb{F}_{p^{12}}`$ accumulator $f$, executing `fp12_sqr(f, f)` **once** per bit instead of $m$ times.

2. **Fixed-Argument Precomputation (`ep2_precompute` / `elips_pairing_prec`, Costello–Stebila *ePrint 2010/342*):**
   Notice that in `dbl_line` and `add_line`, $`(c_0, c_3, c_5) = (y_P \cdot L_a,\; L_c,\; x_P \cdot L_b)`$ where $`(L_a, L_b, L_c) \in (\mathbb{F}_{p^2})^3`$ depend **exclusively on $`Q`$**! Precomputing the array of `ep2_line_t` triples once for a fixed $Q$ eliminates 100% of $`G_2`$ curve doublings, additions, subgroup checks, and affine conversions on subsequent pairings—while returning **bit-for-bit identical** Miller outputs to `pairing_miller`.

---

### 5.5 Final Exponentiation & Cyclotomic Subgroup Compression

To map a raw Miller output $`f \in \mathbb{F}_{p^k}^*`$ uniquely into $`\mu_r \subset \mathbb{F}_{p^k}^*`$, we raise $f$ to $\frac{p^k - 1}{r}$, split into an **easy part** (landing in the cyclotomic subgroup $`\mathbb{G}_{\Phi_k}(p)`$ of order $`\Phi_k(p)`$) and a **hard part** (raising to $`\lambda = \Phi_k(p)/r`$):

#### Easy Part: Mapping Into $`\mathbb{G}_{\Phi_k}(p)`$ (Where Inversion Becomes Free Conjugation!)
- **For $k = 12$ ($`\Phi_{12}(p) = p^4 - p^2 + 1`$):**

  $`\displaystyle \frac{p^{12} - 1}{p^4 - p^2 + 1} = (p^6 - 1)(p^2 + 1) \implies m = \bigl(f^{p^6} \cdot f^{-1}\bigr)^{p^2 + 1} = \bigl(\bar{f} \cdot f^{-1}\bigr)^{p^2} \cdot \bigl(\bar{f} \cdot f^{-1}\bigr).`$

  Cost: **1 `fp12_inv` + 1 conjugation + 1 $`p^2`$-Frobenius + 2 `fp12_mul`**. Every element $`g \in \mathbb{G}_{\Phi_{12}}(p)`$ satisfies $g^{p^6 + 1} = 1 \implies g^{-1} = g^{p^6} = \bar{g}$ (**0 multiplications**!).
- **For $k = 16$ ($`\Phi_{16}(p) = p^8 + 1`$):**

  $`\displaystyle \frac{p^{16} - 1}{p^8 + 1} = p^8 - 1 \implies m = f^{p^8} \cdot f^{-1}.`$

  Since $w^{16} = 2$ and $p \equiv 5 \pmod 8$, $w^{p^8 - 1} = 2^{(p^8 - 1)/16} \equiv -1 \pmod p$, so $w^{p^8} = -w$: the $`p^8`$-Frobenius on $`\mathbb{F}_{p^{16}}`$ (`fp16_conj`) simply negates all odd powers of $w$, and $g^{-1} = g^{p^8}$ for all $`g \in \mathbb{G}_{\Phi_{16}}(p)`$!

#### Cyclotomic Squaring Progression
Inside the hard part, 80–90% of runtime is spent squaring elements of $`\mathbb{G}_{\Phi_k}(p)`$:

1. **Granger–Scott Squaring for $k = 12$ (`fp12_sqr_cyc`, PKC 2010 — $`9 S_2 = 18M`$ vs. $36M$):**
   View $`\mathbb{F}_{p^{12}} = \mathbb{F}_{p^4}[w]/(w^3 - s)`$ where $`\mathbb{F}_{p^4} = \mathbb{F}_{p^2}[s]/(s^2 - \xi)`$ ($s = w^3$), grouping $`g = c_0 + c_1 w + c_2 w^2`$ with $`c_0 = (g_0, g_3), c_1 = (g_1, g_4), c_2 = (g_2, g_5) \in \mathbb{F}_{p^4}`$. For $`g \in \mathbb{G}_{\Phi_{12}}(p)`$, the cyclotomic identities $g^{p^4 - p^2 + 1} = 1$ and $g^{p^6 + 1} = 1$ constrain $`g^2 = h_0 + h_1 w + h_2 w^2`$ to satisfy:

   $`\displaystyle h_0 = 3 c_0^2 - 2\overline{c_0}, \qquad h_1 = 3 s c_2^2 + 2\overline{c_1}, \qquad h_2 = 3 c_1^2 - 2\overline{c_2},`$

   where each $`\mathbb{F}_{p^4}`$ squaring `fp4_sqr` uses $`3 S_2`$ (`(a+b)^2 - a^2 - b^2`), totaling **$`3 \times 3 S_2 = 9 S_2 = 18M`$** (2$`\times`$ faster than general `fp12_sqr`).

2. **Karabina 4-Coordinate Compression (`fp12_sqr_cyc_run`, Math. Comp. 2013 — $`6 S_2 = 12M`$ per step + $`1 I_2`$ decompress):**
   Dropping $`c_0 = (g_0, g_3)`$ and retaining only $`(g_1, g_2, g_4, g_5)`$ reduces squaring to **6 $`\mathbb{F}_{p^2}`$ squarings and 0 multiplications**:

   $`\displaystyle h_1 = 2g_1 + 6\xi g_2 g_5, \quad h_2 = 3(g_1^2 + \xi g_4^2) - 2g_2, \quad h_4 = 3(g_2^2 + \xi g_5^2) - 2g_4, \quad h_5 = 2g_5 + 6 g_1 g_4.`$

   **Branchless Singular-Case Decompression (`fp12_decompress`):** Recovering $`g_3`$ normally divides by $`4g_1`$ via $`4 g_1 g_3 = 3 g_2^2 + \xi g_5^2 - 2g_4`$, which degenerates if $`g_1 = 0`$! Using the companion cyclotomic relation $`4\xi g_5 g_3 = g_1^2 - 2g_2 + 3\xi g_4^2`$, `fp12_decompress` computes **both** numerators and denominators and selects `(n2, d2)` iff `g1 == 0` under `ct_mask`, followed by $`g_0 = 1 + \xi(g_1 g_5 - 3 g_2 g_4 + 2 g_3^2)`$. Why can $`g_1 = g_5 = 0`$ never fail? Because setting $`g_1 = g_5 = 0`$ in the cyclotomic equations forces either $`(g_2, g_4) = (0, 0)`$ (the identity $g = 1$, where `fp2_inv(0) = 0` yields $`g_3 = 0, g_0 = 1`$!) or $`g_2^3 = \frac{8}{27\xi}`$, which `gen_params.py` proves is a **cubic non-residue** in $`\mathbb{F}_{p^2}`$ for every curve in ELiPS! Used whenever a zero-digit run in `ELIPS_PARAM` reaches `ELIPS_KARABINA_MIN_RUN` (e.g., BN-462's 87-zero run).

3. **KSS16 Cyclotomic Squaring (`fp16_sqr_cyc`, $`2 S_8 = 36M`$ vs. $54M$):**
   Writing $`g = A + B w \in \mathbb{F}_{p^8}[w]/(w^2 - s)`$, $`g \in \mu_{p^8 + 1} \iff 1 = g \cdot g^{p^8} = (A + B w)(A - B w) = A^2 - s B^2 \implies s B^2 = A^2 - 1`$. Hence:

   $`\displaystyle g^2 = (A^2 + s B^2) + 2AB w = (2A^2 - 1) + \bigl((A + B)^2 - A^2 - B^2\bigr)w,`$

   costing just **two $`\mathbb{F}_{p^8}`$ squarings** ($2 \times 18M = 36M$)!

#### Hard-Part Polynomial Chains
- **BLS12 ($3\lambda$ Chain, `pairing_final_exp_fast`):**

  $`\displaystyle 3 \cdot \frac{p^4 - p^2 + 1}{r} = (x - 1)^2 (x + p)(x^2 + p^2 - 1) + 3.`$

  Evaluated in 5 `fp12_exp_param` ($m \mapsto m^x$) calls, 2 Frobenius maps, and 1 cyclotomic cube $m^3$. Because $\gcd(3, r) = 1$, $e^3$ is an isomorphism of $`\mu_r`$, preserving bilinearity and non-degeneracy identically.
- **BN (Exact $\lambda$ Chain, `pairing_final_exp_fast`):**

  $`\displaystyle \frac{p^4 - p^2 + 1}{r} = d_0 + d_1 p + d_2 p^2 + d_3 p^3, \quad \begin{cases} d_0 = -36x^3 - 30x^2 - 18x - 2, \\ d_1 = -36x^3 - 18x^2 - 12x + 1, \\ d_2 = 6x^2 + 1, \quad d_3 = 1, \end{cases}`$

  regrouped via $`u_1 = m^x, u_2 = u_1^x, u_3 = u_2^x`$ as $`u_3^{-36 - 36p} \cdot u_2^{-30 - 18p + 6p^2} \cdot u_1^{-18 - 12p} \cdot m^{-2 + p + p^2 + p^3}`$ (only **3** `fp12_exp_param` calls and exact stray factor $1$).
- **KSS16 (8-Stream Base-$`p`$ Frobenius Shamir, `kss16_final_exp`):**
  Decomposes $`E_{\text{hard}} = \frac{p^8 + 1}{r} = \sum_{i=0}^{7} c_i p^i`$ ($`0 \le c_i < p`$, max $330$ bits vs. $2{,}449$ bits), precomputes $`m_i = m^{p^i}`$ via 7 Frobenius applications, and runs a 330-step simultaneous Shamir square-and-multiply using `fp16_sqr_cyc` ($8.3\times$ speedup).

#### Constant-Time $`G_T`$ Exponentiation (`fp12_exp_gt` in `src/arith/fpx.c`)
For a secret exponent $k$ on $`a \in G_T \subset \mathbb{G}_{\Phi_{12}}(p)`$, $`\pi_p(a) = a^p = a^{p \bmod r}`$ acts with the exact same short multiplier as $\psi$ on $`G_2`$ ($x$ on BLS12, $6x^2$ on BN). `fp12_exp_gt` decomposes $k \bmod r$ via constant-time `glv_divrem` into 4 digits in base $|x|$ (BLS12, 1-bit $\times$ 4-stream = 16-entry table) or 2 digits in base $6x^2$ (BN, 2-bit $\times$ 2-stream = 16-entry table), scanning all 16 table entries per step with `fp12_cselect` and squaring with `fp12_sqr_cyc` (`208.6 µs` on Apple M2 Max vs. `501.9 µs` variable-time `gt_exp` — simultaneously **constant-time and $2.4\times$ faster**!).

---

## 6. RFC 9380 Hash-to-Curve, Point Serialization & IETF BLS Signatures

### 6.1 Uniform Hashing to Finite Fields (`expand_message_xmd` & `hash_to_field`)

Mapping an arbitrary byte string $`\text{msg} \in \{0, 1\}^*`$ indifferentiably from a random oracle onto $`G_1`$ or $`G_2`$ (`encode_to_curve` for $1$ element; `hash_to_curve` for $2$ independent elements added together so the output distribution is statistically uniform rather than covering only $\approx \frac{1}{2}$ of curve points) begins with **RFC 9380 §5.3.1 `expand_message_xmd` over SHA-256**:

1. **Oversized Domain Separation Tag Folding (§5.3.3):** If $`|\text{DST}| > 255`$, replace $`\text{DST} \leftarrow \mathrm{SHA256}(\texttt{"H2C-OVERSIZE-DST-"} \mathbin{\|} \text{DST})`$ ($32$ bytes), then form $`\text{DST}' = \text{DST} \mathbin{\|} \mathrm{I2OSP}(|\text{DST}|, 1)`$.
2. **Counter-Mode XOR Expansion:** With block size $`s_{\text{in}} = 64`$ bytes and digest size $`b_{\text{in}} = 32`$ bytes, request $`\ell = \lceil \text{len\_in\_bytes} / 32 \rceil`$ blocks ($\ell \le 255$):

   $`\displaystyle b_0 = \mathrm{SHA256}\bigl(0^{64} \mathbin{\|} \text{msg} \mathbin{\|} \mathrm{I2OSP}(\text{len\_in\_bytes}, 2) \mathbin{\|} \texttt{0x00} \mathbin{\|} \text{DST}'\bigr),`$

   $`\displaystyle b_1 = \mathrm{SHA256}(b_0 \mathbin{\|} \texttt{0x01} \mathbin{\|} \text{DST}'), \qquad b_i = \mathrm{SHA256}\bigl((b_0 \oplus b_{i-1}) \mathbin{\|} \mathrm{I2OSP}(i, 1) \mathbin{\|} \text{DST}'\bigr) \quad (2 \le i \le \ell).`$

3. **128-Bit Bias-Elimination Width $L$:** Each base-field coordinate draws $`L = \bigl\lceil (\lceil\log_2 p\rceil + 128) / 8 \bigr\rceil`$ big-endian bytes ($L = 64$ bytes $= 512$ bits on BLS12-381; $L = 74$ bytes $= 592$ bits on BLS12-461 and BN-462) and reduces $\mathrm{OS2IP}(\cdot) \bmod p$ via constant-time `elips_mod_wide` (`src/arith/wide.c`), bounding statistical distance from uniform over $`\mathbb{F}_p`$ below $2^{-128}$.

---

### 6.2 Constant-Time Rational Maps: Simplified SWU + Isogeny vs. Shallue–van de Woestijne

Shallue–Woestijne–Ulas's simplified map (**SSWU**, RFC 9380 §6.6.2) requires a short Weierstrass curve $y^2 = g(x) = x^3 + A x + B$ with **$`A \neq 0`$ and $`B \neq 0`$**, whereas all BLS12 and BN curves have $A = 0$ ($j = 0$). ELiPS solves this in two complementary ways:

#### Approach A (BLS12-381 Registered Suites): SSWU on an Isogenous Curve + Rational Horner Isogeny
For interoperability with the IETF standard suites `BLS12381G1_XMD:SHA-256_SSWU_RO_` and `BLS12381G2_XMD:SHA-256_SSWU_RO_`, `u` is mapped via SSWU onto an auxiliary curve $`E_{\text{iso}} : y^2 = x^3 + A' x + B'`$ ($A' B' \neq 0$):
```math
t = Z^2 u^4 + Z u^2, \qquad x_1 = \begin{cases} B' / (Z A') & \text{if } t = 0, \\ (-B' / A')(1 + t^{-1}) & \text{if } t \neq 0, \end{cases} \qquad x_2 = Z u^2 x_1.
```
Notice the algebraic identity behind SSWU:
```math
g(x_2) = (Z u^2)^3 x_1^3 + A' Z u^2 x_1 + B' = (Z u^2)^3 g(x_1)!
```
Since $Z$ is chosen as a **non-square** in the field ($Z = 11$ in $`\mathbb{F}_p`$; $Z = -(2 + u)$ in $`\mathbb{F}_{p^2}`$), $(Z u^2)^3$ is a non-square for $u \neq 0$, so **at least one of $`g(x_1)`$ and $`g(x_2)`$ is guaranteed to be a square**! After fixing the parity $`\mathrm{sgn}_0(y) = \mathrm{sgn}_0(u)`$, the point $`(x, y) \in E_{\text{iso}}`$ is pushed across to $E$ via a rational **11-isogeny** on $`G_1`$ or **3-isogeny** on $`G_2`$ evaluated by Horner's rule (`iso_map` in `src/hash/h2c_tmpl.h`):
```math
x_E = \frac{x_{\text{num}}(x)}{x_{\text{den}}(x)}, \qquad y_E = y \cdot \frac{y_{\text{num}}(x)}{y_{\text{den}}(x)}.
```

#### Theorem: Single-Exponentiation $q \equiv 9 \pmod{16}$ Square-Root Trick (`sswu_root` in `src/hash/h2c_tmpl.h`)
Naively computing both $`\sqrt{g(x_1)}`$ and $`\sqrt{g(x_2)}`$ in $`\mathbb{F}_{p^2}`$ (`fp2_sqrt`) in constant time requires $2 \times 2 = \mathbf{4}$ full $`\mathbb{F}_{p^2}`$ exponentiations!
Observe instead that $p \equiv 3 \pmod 4 \implies q = p^2 \equiv 9 \pmod{16}$, so $\frac{q - 1}{8}$ is odd and the 2-Sylow subgroup of $`\mathbb{F}_{p^2}^*`$ is cyclic of order $8$, generated by a primitive 8th root of unity $`\zeta_8`$. Compute **one single exponentiation**:
```math
y_{\text{cand}} = g(x_1)^{(q + 7)/16} \in \mathbb{F}_{p^2}.
```
For $`g(x_1) \neq 0`$, raise the ratio $`y_{\text{cand}}^2 / g(x_1)`$ to the 8th power:
```math
\left(\frac{y_{\text{cand}}^2}{g(x_1)}\right)^8 = g(x_1)^{q + 7 - 8} = g(x_1)^{q - 1} = 1 \implies y_{\text{cand}}^2 = g(x_1) \cdot \zeta_8^k \quad \text{for a unique } k \in \{0, 1, \dots, 7\}!
```
- **If $k$ is even ($`k \in \{0, 2, 4, 6\}`$):** $`\zeta_8^k = (\zeta_8^{k/2})^2`$ is a square, so $`g(x_1)`$ **is a square**, and $`(y_{\text{cand}} \cdot \zeta_8^{-k/2})^2 = g(x_1)`$!
- **If $k$ is odd ($`k \in \{1, 3, 5, 7\}`$):** Both $Z^3$ and $`\zeta_8^{-k}`$ are **non-squares** in $`\mathbb{F}_{p^2}^*`$, so their product $`Z^3 \zeta_8^{-k}`$ **is a square** $`\texttt{FIX}[k]^2 \in \mathbb{F}_{p^2}^*`$, and

  $`\displaystyle \bigl(y_{\text{cand}} \cdot \texttt{FIX}[k] \cdot u^3\bigr)^2 = g(x_1) \zeta_8^k \cdot Z^3 \zeta_8^{-k} \cdot u^6 = (Z u^2)^3 g(x_1) = g(x_2)!`$

Scanning $k = 0, \dots, 7$ by comparing $`y_{\text{cand}}^2 \stackrel{?}{=} g(x_1) \zeta_8^k`$ under `ct_mask` avoids even a division and cuts 4 exponentiations down to **1**!

#### Approach B (BLS12-461 & BN-462): Direct Shallue–van de Woestijne (SVDW, RFC 9380 §6.6.1)
SVDW maps directly onto $y^2 = x^3 + b$ ($A = 0$) with **no isogeny**, constructing three candidate abscissae $`x_1, x_2, x_3`$ such that $`g(x_1) g(x_2) g(x_3)`$ is a non-zero square whenever $g(Z)$ satisfies RFC 9380 Appendix H.1, so at least one $`g(x_i)`$ is square. `src/hash/h2c_tmpl.h` computes all three square roots unconditionally and selects the first valid $`(x_i, y_i)`$ in priority order $`x_1 \prec x_2 \prec x_3`$ via `ct_mask`.

---

### 6.3 Fast Endomorphism $`G_2`$ Cofactor Clearing (`clear_cofactor_g2`)

Multiplying a mapped twist point $`Q \in E'(\mathbb{F}_{p^2})`$ directly by the full $`G_2`$ cofactor $`h_2`$ (or $`h_{\text{eff}}`$) requires a 381-to-462-bit ladder. Using $`\psi^2 - [t]\psi + [p] = 0`$ on $`E'(\mathbb{F}_{p^2})`$:

- **BLS12-381 / BLS12-461 (Budroni–Pintore, *ePrint 2017/419*):** Expresses $`[h_{\text{eff}}]Q = [x^2 - x - 1]Q + [x - 1]\psi(Q) + [2]\psi^2(Q)`$, evaluated via a single joint 2-scalar ladder `ep2_mul2` over $|x^2 - x - 1|$ ($127$ bits) and $|x - 1|$ ($64$ bits) plus one doubling and two free $\psi$ maps.
- **BN-462 (Exact $`[h_2]Q`$ Single-Ladder Identity in `src/hash/hash_to_curve.c`):** On BN curves, $`h_2 = p + t - 1 = p + 6x^2`$ and $t = 6x^2 + 1$. Substituting $`[p] = [t]\psi - \psi^2 = [6x^2 + 1]\psi - \psi^2`$ eliminates $p$ completely and collapses both scalar multiplications into **one single 231-bit ladder**:

  $`\displaystyle [h_2]Q = [6x^2]Q + [6x^2 + 1]\psi(Q) - \psi^2(Q) = [6x^2]\bigl(Q + \psi(Q)\bigr) + \psi(Q) - \psi^2(Q)!`$

---

### 6.4 Canonical Zcash / IETF Point Serialization (`src/arith/serialize.c`)

BLS12-381 (`FP_SER_BYTES = 48`: $`G_1`$ compressed $= 48$ B, uncompressed $= 96$ B; $`G_2`$ compressed $= 96$ B, uncompressed $= 192$ B) reserves the **top three bits of byte 0** (`0xe0` — guaranteed unused by coordinates because $381 \le 8 \times 48 - 3 = 381$ and $462 \le 8 \times 58 - 2$, padded to `FP_SER_BYTES` where needed):
- `0x80` (`FLAG_COMPRESSED`): `1` for $`x`$-only compressed encoding, `0` for $(x, y)$ uncompressed.
- `0x40` (`FLAG_INFINITY`): `1` iff $P = \mathcal{O}$ (all remaining bits **must** be zero; setting `FLAG_SIGN` with `FLAG_INFINITY` is rejected).
- `0x20` (`FLAG_SIGN`): in compressed non-infinity points, equals `lex_largest(y)` ($1$ iff $`y > \frac{p-1}{2}`$ in $`\mathbb{F}_p`$, or $`y_1 > \frac{p-1}{2} \lor (y_1 = 0 \land y_0 > \frac{p-1}{2})`$ in $`\mathbb{F}_{p^2}`$, serialized **imaginary component $`c_1`$ first, then real component $`c_0`$**).

Deserialization enforces a strict deterministic 5-stage validation order so error codes unambiguously name the first violated invariant:
```math
\texttt{ERR\_FLAGS} \longrightarrow \texttt{ERR\_NONCANONICAL } (\ge p) \longrightarrow \texttt{ERR\_NO\_SQRT} \longrightarrow \texttt{ERR\_NOT\_ON\_CURVE} \longrightarrow \texttt{ERR\_NOT\_IN\_GROUP}.
```

---

### 6.5 IETF BLS Digital Signatures & Rogue-Key Defense (`src/bls/bls.c`)

ELiPS implements the **`BLS_SIG_BLS12381G2_XMD:SHA-256_SSWU_RO_POP_`** ciphersuite of `draft-irtf-cfrg-bls-signature` (minimal-pubkey-size: public keys in $`G_1`$, 48 bytes; signatures in $`G_2`$, 96 bytes):

1. **Key Generation (`elips_bls_keygen`):** Requires $|\text{IKM}| \ge 32$ bytes, sets `salt = SHA256("BLS-SIG-KEYGEN-SALT-")`, extracts $`\text{PRK} = \text{HKDF-Extract}(\text{salt}, \text{IKM} \mathbin{\|} \texttt{0x00})`$, expands $`L = \lceil 1.5 \lceil\log_2 r\rceil / 8\rceil = 48`$ bytes $\text{OKM} = \text{HKDF-Expand}(\text{PRK}, \mathrm{I2OSP}(48, 2), 48)$, reduces $\text{sk} = \mathrm{OS2IP}(\text{OKM}) \bmod r$ via `elips_scalar_reduce_wide`, and re-hashes `salt <- SHA256(salt)` only in the $2^{-255}$ event $\text{sk} = 0$. Public key: $`\text{pk} = [\text{sk}]G_1`$ via constant-time 2D `ep_mul_glv` (rejecting $`\text{sk} \notin [1, r-1]`$).
2. **Signing (`elips_bls_sign`):** Computes $`H_m = \mathrm{hash\_to\_g2}(m, \texttt{DST\_SIG}) \in G_2`$ and $`\sigma = [\text{sk}] H_m`$ via constant-time 4D `ep2_mul_glv`, zeroizing scalar buffers on exit.
3. **Single-Multi-Pairing Verification (`elips_bls_verify` & `elips_bls_aggregate_verify`):**
   By bilinearity, $`\sigma = [\text{sk}] H_m \iff e(\text{pk}, H_m) = e([\text{sk}]G_1, H_m) = e(G_1, [\text{sk}]H_m) = e(G_1, \sigma)`$. Moving $`e(G_1, \sigma)`$ across via $`e(G_1, \sigma)^{-1} = e(-G_1, \sigma)`$ turns verification of $n$ message-key pairs into a **single $`(n + 1)`$-term multi-pairing** with **one final exponentiation**:

   $`\displaystyle e(-G_1,\; \sigma_{\text{agg}}) \cdot \prod_{i=1}^{n} e\bigl(\text{pk}_i,\; H_{\text{SIG}}(m_i)\bigr) \stackrel{?}{=} 1_{\mathbb{F}_{p^{12}}}.`$

   For `elips_bls_aggregate_verify` (distinct messages), `has_duplicate_msg` checks pairwise message distinctness first, as required by the Basic / PoP multi-message rule when no PoPs are supplied.

#### Mathematical Anatomy of the Rogue-Key Attack & Proof-of-Possession Isolation
Suppose $n$ signers sign the **same** message $m$ (`FastAggregateVerify`), where verification checks $`e(-G_1, \sigma_{\text{agg}}) \cdot e\bigl(\sum_{i=1}^n \text{pk}_i, H_{\text{SIG}}(m)\bigr) = 1`$.
- **The Rogue-Key Attack (Without PoP):** An adversary observes honest public keys $`\text{pk}_1, \dots, \text{pk}_{n-1}`$, picks a known scalar $`\alpha \in \mathbb{F}_r^*`$, and registers the rogue public key

  $`\displaystyle \text{pk}_n = [\alpha]G_1 - \sum_{i=1}^{n-1} \text{pk}_i`$

  (whose discrete logarithm $`\text{sk}_n`$ the adversary **does not know**!). Then $`\sum_{i=1}^n \text{pk}_i = [\alpha]G_1`$, allowing the adversary alone to forge $`\sigma_{\text{agg}} = [\alpha] H_{\text{SIG}}(m)`$ on **any** message $m$ without a single honest signer participating!
- **Why Proof of Possession (`BLS_POP_`) Closes Both Rogue-Key Cancellation and Cross-Tag Replay:**
  `elips_bls_fast_aggregate_verify` requires every signer $i$ to present $`\pi_i = [\text{sk}_i] H_{\text{POP}}(\text{pk}_i)`$ verified via $`e(-G_1, \pi_i) \cdot e\bigl(\text{pk}_i, H_{\text{POP}}(\text{pk}_i)\bigr) = 1`$ (computable only if signer $i$ knows $`\text{sk}_i`$ under the Computational co-Diffie–Hellman assumption). Crucially, `DST_POP` (`"BLS_POP_BLS12381G2_..."`) differs at the prefix from `DST_SIG` (`"BLS_SIG_BLS12381G2_..."`), so $`H_{\text{POP}}`$ and $`H_{\text{SIG}}`$ are independent random oracles: a published Proof of Possession $`\pi_i`$ can **never** be replayed as a valid message signature on $`m = \mathrm{serialize}(\text{pk}_i)`$.

---

## 7. End-to-End Complexity & Measured Performance Reference

### 7.1 Algebraic Operation Counts Across Curves

| Primitive | BLS12-381 ($n = 6$) | BN-462 ($n = 8$) | KSS16-339 ($n = 6$) |
|---|---|---|---|
| Tower multiplication (`fp12_mul` / `fp16_mul`) | $54M$ ($18R$ lazy) | $54M$ ($54R$ eager) | $81M$ (4-level bitrev Karatsuba) |
| Tower squaring (`fp12_sqr` / `fp16_sqr`) | $36M$ | $36M$ | $54M$ (2M Chung–Hasan base) |
| Cyclotomic squaring (`fp12_sqr_cyc` / `fp16_sqr_cyc`) | $18M$ ($12M$ Karabina) | $18M$ ($12M$ Karabina) | $36M$ ($`2 S_8`$) |
| Sparse Miller line product | $39M$ ($12R$ rotated lazy) | $39M$ ($39R$ rotated eager) | $72M$ (`fp16_mul_sparse_013`) |
| $`G_1`$ subgroup check (`ep_in_subgroup`) | $`128`$-bit $`\phi(P) \stackrel{?}{=} [-x^2]P`$ | $0$ ladders ($`h_1 = 1`$, curve eq) | $`263`$-bit $`[r]P = \mathcal{O}`$ |
| $`G_2`$ subgroup check (`ep2_in_subgroup` / `kss16_g2`) | $`64`$-bit $`\psi(Q) \stackrel{?}{=} [x]Q`$ | $`231`$-bit $`\psi(Q) \stackrel{?}{=} [6x^2]Q`$ | $`35`$-bit Frobenius + $`\mathbb{F}_{p^4}`$ 2-descent |
| Optimal ate Miller loop length | $64$ bits ($\lvert x\rvert$) | $117$ bits ($6x + 2$) + $2$ lines | $35$ bits ($x$) + $`f_{2,\tilde{\pi}^5}^{-1} \cdot \ell_{[x],\tilde{\pi}}`$ |

### 7.2 Measured Latency Across Architectures

> [!NOTE]
> The x86-64 column reproduces the canonical baseline recorded in `bench/baseline.json` (`Intel(R) Xeon(R) Processor @ 2.10GHz`, medians in µs). The AArch64 column records medians measured on Apple Silicon (`Apple M2 Max`, `AppleClang 21.0.0 -O3`, medians over 8 ABBA rounds of 9 reps) with `fp_mul_aarch64.S`, `fp_addsub_aarch64.S`, and the 6-limb zero-spill lazy tower (`fp_lazy_aarch64.S`, `fp2_mulx2_aarch64.S`, `fp6_comb_x2_aarch64.S`, `fp12_line_comb_x2_aarch64.S`). A re-measurement of the BLS12-381 and BN-462 figures is in `PAIRING-PERFORMANCE.md`.

| BLS12-381 Operation | x86-64 Xeon @ 2.10 GHz (`baseline.json`) | Apple M2 Max (AArch64 Eager + C `add/sub`) | Apple M2 Max (AArch64 Full Assembly + Lazy Tower) | Apple Silicon Speedup |
|---|---:|---:|---:|---:|
| `ep_mul_glv` ($`G_1`$ CT GLV) | $149.1\text{ µs}$ | $90.0\text{ µs}$ | $81.4\text{ µs}$ | $1.11\times$ |
| `ep2_mul_glv` ($`G_2`$ CT 4D GLS) | $292.1\text{ µs}$ | $209.7\text{ µs}$ | $180.9\text{ µs}$ | $1.16\times$ |
| `gt_exp_ct` ($`G_T`$ CT 4D Frobenius) | $348.2\text{ µs}$ | $293.4\text{ µs}$ | $208.6\text{ µs}$ | **$`1.41\times`$** |
| `ep_in_subgroup` ($`G_1`$ check) | $65.0\text{ µs}$ | $41.4\text{ µs}$ | $36.3\text{ µs}$ | $1.14\times$ |
| `ep2_in_subgroup` ($`G_2`$ check) | $71.5\text{ µs}$ | $52.7\text{ µs}$ | $45.1\text{ µs}$ | $1.17\times$ |
| `hash_to_g1` (RFC 9380 SSWU + 11-iso) | $233.4\text{ µs}$ | $144.6\text{ µs}$ | $137.6\text{ µs}$ | $1.05\times$ |
| `hash_to_g2` (RFC 9380 SSWU + 3-iso) | $581.5\text{ µs}$ | $435.9\text{ µs}$ | $385.5\text{ µs}$ | $1.13\times$ |
| `miller` (Optimal ate Miller loop) | $366.6\text{ µs}$ | $312.4\text{ µs}$ | $220.8\text{ µs}$ | **$`1.41\times`$** |
| `final_exp` (Easy + $3\lambda$ Granger–Scott) | $466.0\text{ µs}$ | $390.9\text{ µs}$ | $305.8\text{ µs}$ | **$`1.28\times`$** |
| `elips_pairing` (Subgroup + Miller + FE) | $974.5\text{ µs}$ | $790.1\text{ µs}$ | $625.3\text{ µs}$ | **$`1.26\times`$** |
| `elips_bls_sign` ($`H_{\text{SIG}} + \text{4D } G_2`$) | $883.8\text{ µs}$ | $650.4\text{ µs}$ | $574.4\text{ µs}$ | $1.13\times$ |
| `elips_bls_verify` ($`H_{\text{SIG}} + \text{2-pair multi}`$) | $2209.6\text{ µs}$ | $1709.1\text{ µs}$ | $1428.8\text{ µs}$ | **$`1.20\times`$** |

| Additional Curve Highlights (Apple M2 Max, Full AArch64 Assembly) | Median Latency | Key Mathematical Driver |
|---|---:|---|
| **BN-462** `ep_in_subgroup` | $0.4\text{ µs}$ | Prime-order curve $`h_1 = 1`$ (curve equation only) |
| **BN-462** `miller` / `final_exp` / `elips_pairing` | $724.6\text{ µs}$ / $433.8\text{ µs}$ / $1443.1\text{ µs}$ | 8-limb `fp_{mul,add,sub}_8_aarch64.S` + 87-zero Karabina run + exact $\lambda$ chain |
| **KSS16-339** `kss16_g2_in_subgroup` | $414.2\text{ µs}$ | 35-bit $`[x]Q' + \tilde{\pi}(Q') = [2]\tilde{\pi}^5(Q')`$ + $`\mathbb{F}_{p^4}`$ 2-descent halving check |
| **KSS16-339** `kss16_opt_ate_miller` / `kss16_final_exp` / `kss16_opt_ate_pairing` | $476.7\text{ µs}$ / $3.08\text{ ms}$ / $4.96\text{ ms}$ | 4-level bit-reversed Karatsuba $`\mathbb{F}_{p^{16}}`$ + 35-bit Vercauteren loop + 8-stream Shamir FE |
