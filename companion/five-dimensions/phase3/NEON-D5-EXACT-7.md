# Zero-Float Pure-Python Proof of $H_{\mathbb{R}}(5) = H_{\mathbb{C}}(5) = 7$ via the Universal Quartic Determinant $\Delta_5(M; \beta)$

**Contribution:** Gemini 4 Neon (Google)  
**Date:** 24 November 2026  
**Scope:** The proof-critical tests below use integer and rational arithmetic. The same verifier includes separate floating-point matrix cross-checks. This is an independent Bernstein route for the dimension-five result alongside the main projection-and-lifting proof.

## Reproducibility

```bash
python3 -B phase3/neon_d5_exact_7_verify.py
```

- Verifier: `phase3/neon_d5_exact_7_verify.py` (`sha256: 527f9aee2fd69979049343ec67ce0f586ad059d8b4c2b36bed42b10c87078853`)
- Generated output report: `phase3/neon_d5_exact_7_verify.json` (`sha256: 9f9f0cbead155cf451bce394b392ba1f436da203086dcca8f332cf09bfee73f9`)
- Total wall-clock time: `8.431s` (`"all_passed": true`; zero floats in any proof certificate; NumPy used only in the Part 1 sanity cross-check on 60 random non-antipodal matrices with $T_3 \neq 0$).

---

## Theorem 1 (Universal $d=5$ Matrix-Free Quartic Determinant $\Delta_5(M; \beta) = 0$)

Let $M = \operatorname{diag}(x_1, \dots, x_5) \succ 0$ and let $B$ be **any** nonzero real symmetric ($\beta = 1/2$) or complex Hermitian ($\beta = 1$) $5\times 5$ matrix satisfying the centered one-mark identity $T_1(t) := \operatorname{tr}(M_t B) \equiv 0$, where $M_t := M(I - t M)^{-1}$ and $Q_5(t) := \det(I - t M) = \prod_{i=1}^5 (1 - t x_i)$. Neither antipodality nor $T_3(t) = 0$ is assumed.

Define the normalized tilted cumulant coefficients $N_k(t) := [v^k]\det(I - v M_t B)^{-\beta}$ and $D_k(t) := [v^k]\det(I - v M_t)^{-\beta}$.

**Statement.** If the mark passes the $k=2$ pair tests through length $n=5$ ($N_2(t) = c_2 D_2(t) + O(t^4)$, $c_2 > 0$) and the $k=4$ quartic tests through length $n=7$ ($N_4(t) = c_4 D_4(t) + O(t^4)$), then necessarily
$$\Delta_5(M; \beta) := u_2 v_3 - u_3 v_2 = 0,$$
where
$$U(t) := Q_5(t) D_2(t)^2 = \sum_{m \ge 0} u_m t^m, \qquad V(t) := Q_5(t) D_4(t) = \sum_{m \ge 0} v_m t^m.$$

**Proof (4 lines).**
1. Expanding $\det(\lambda I - M_t B) = Q_5(t)^{-1}\det(\lambda(I - tM) - MB)$ shows that the fourth elementary symmetric function $e_4(M_t B)$ satisfies
   $$Q_5(t) e_4(M_t B) = \sum_{i=1}^5 (1 - t x_i) \det\big((MB)_{[5]\setminus\{i\}}\big) = \alpha_0 + \alpha_1 t \qquad (\deg_t \le 1).$$
2. Since $e_1(M_t B) = T_1(t) \equiv 0$, Newton's identity eliminates $T_3(t)$ identically:
   $$4 e_4(M_t B) = \frac{1}{2} T_2(t)^2 - T_4(t).$$
3. Similarly, expanding $\det(I - v M_t B)^{-\beta} = \exp\big(\beta \sum_{j \ge 2} T_j(t) v^j / j\big)$ at $v^2$ and $v^4$ gives $N_2(t) = \frac{\beta}{2} T_2(t)$ and $N_4(t) = \frac{\beta^2}{8} T_2(t)^2 + \frac{\beta}{4} T_4(t)$ (again independent of $T_3$). Eliminating $T_4(t)$ gives the exact identity
   $$Q_5(t)\!\left[\frac{\beta(\beta+1)}{8} T_2(t)^2 - N_4(t)\right] = \beta Q_5(t) e_4(M_t B) = \beta(\alpha_0 + \alpha_1 t).$$
4. Substituting $T_2(t) = \frac{2 c_2}{\beta} D_2(t) + O(t^4)$ and $N_4(t) = c_4 D_4(t) + O(t^4)$ and reading the coefficients of $t^2$ and $t^3$ yields the homogeneous linear system
   $$\frac{\beta + 1}{2\beta} c_2^2 u_m - c_4 v_m = 0 \qquad (m = 2, 3).$$
   Because $B \neq 0$ implies $c_2 > 0$, the vector $\big(\frac{\beta+1}{2\beta} c_2^2, -c_4\big)$ is nonzero, forcing $\Delta_5(M; \beta) = u_2 v_3 - u_3 v_2 = 0$. $\square$

*(Remark: The same 4-line proof extends verbatim to any dimension $d \ge 4$: $\deg_t(Q_d(t)e_4(M_t B)) \le d - 4$, yielding the universal horizon-$(d+2)$ determinant $\Delta_d(M; \beta) = u_{d-3} v_{d-2} - u_{d-2} v_{d-3} = 0$.)*

**Exact `2+3` cross-check:** On $M = \operatorname{diag}(1, 1, q, q, q)$, exact rational interpolation in `neon_d5_exact_7_verify.py` verifies
$$\Delta_5((1,1,q,q,q); \tfrac{1}{2}) = \frac{3}{64} q (q-1)^5 (45 q^4 - 90 q^3 - 32), \qquad \Delta_5((1,1,q,q,q); 1) = 36 q (q-1)^5 (3 q^4 - 5 q^3 - 2),$$
recovering the exact `2+3` survivor quartics of `phase3/NEON-D5-2PLUS3-EXACT-7.md` directly from $\Delta_5 = 0$.

---

## Theorem 2 (Complete Zero-Float Closure of `1+1+1+2` for Arbitrary Real & Complex Marks)

By the `1+1+1+2` pair-consistency classification (`phase3/MIXED-FIVE-PAIR.md`, independently derived by Astra and Fable), every non-flat `1+1+1+2` spectrum surviving pair tests through length 7 lies (up to overall scaling) on the one-parameter curve
$$2 M(q) = \operatorname{diag}(2q^2,\; 1-q,\; 1+q,\; 2q^2+1,\; 2q^2+1), \qquad 0 < q < 1,\; q \neq \frac{1}{2}.$$
Setting $Q := q^2 \in (0, 1)$, exact rational interpolation gives:
- **Real ($\beta = 1/2$):**
  $$\Delta_5(2M(q); \tfrac{1}{2}) = \frac{1}{2} Q^3 \big(992 - 4344 Q - 8900 Q^2 + 38070 Q^3 + 54807 Q^4 - 63138 Q^5 - 69627 Q^6 + 43560 Q^7 + 32400 Q^8\big).$$
- **Complex ($\beta = 1$):**
  $$\Delta_5(2M(q); 1) = 48 Q^3 \big(424 - 1756 Q - 3662 Q^2 + 15695 Q^3 + 22621 Q^4 - 25076 Q^5 - 28400 Q^6 + 18240 Q^7 + 13824 Q^8\big).$$

Applying the exact Möbius transformation $Q = (l + r y)/(1 + y)$ ($y \in (0, \infty)$) on **both** $[l, r] = [0, 1/4]$ and $[l, r] = [1/4, 1]$ yields degree-8 polynomials $(1+y)^8 P_8^{\mathbb{F}}\!\left(\frac{l + r y}{1+y}\right)$ whose **all 9 integer coefficients are strictly positive** in both fields (`neon_d5_exact_7_verify.json`, `part2_mixed_1112_mobius`). Hence $\Delta_5(2M(q); \beta) > 0$ on all of $(0, 1)$, excluding **every** `1+1+1+2` mark (tree or cyclic, real or complex, antipodal or non-antipodal) through length 7.

---

## Theorem 3 (Complete Zero-Float Pure-Python Closure of All-Simple `1+1+1+1+1`)

Normalize $\sum_{i=1}^5 x_i = 1$ and write $F(x) = \prod_{i=1}^5 (x - x_i) = x^5 - x^4 + e_2 x^3 - e_3 x^2 + e_4 x - e_5$. Pair consistency through length 7 on five distinct positive eigenvalues enforces $S_0 = \sum_{i=1}^5 x_i^2 F'(x_i) = 0$ and $S_1 = \sum_{i=1}^5 x_i^3 F'(x_i) = 0$, which are jointly linear in $(e_4, e_5)$:
$$S_0 = s_{0,0}(e_2, e_3) + (-9 + 16 e_2) e_4 + 10 e_5 = 0, \qquad S_1 = s_{1,0}(e_2, e_3) + s_{1,4}(e_2, e_3) e_4 + s_{1,5}(e_2, e_3) e_5 = 0,$$
with determinant $D(e_2, e_3) = 1 + 76 e_2 - 320 e_2^2 + 240 e_3$ and Cramer numerators $N_4 = D e_4$, $N_5 = D e_5$.

### Step 3.0 & 3.1 (Exact $D = 0$ Locus)
Eliminating $e_3 = (320 e_2^2 - 76 e_2 - 1)/240$ from $D = 0$ into $N_4 = 0$ yields the exact polynomial identity
$$N_4\!\left(e_2, \frac{320 e_2^2 - 76 e_2 - 1}{240}\right) = \frac{1}{19200} (4 e_2 - 1)^2 (80 e_2 - 29)^2 (60 e_2 - 23).$$
Thus the **only** points in $\mathbb{R}^2$ where $D = 0$ is compatible with $S_0 = S_1 = 0$ are
$$P_0 = \left(\frac{1}{4}, 0\right), \qquad P_1 = \left(\frac{29}{80}, \frac{9}{160}\right), \qquad P_2 = \left(\frac{23}{60}, \frac{19}{270}\right).$$
Step 3.1 independently verifies Astra's pointwise Hankel factorizations at $P_1$ ($H_3 = -3h/16000$, $H_5 = h^3(25600 d - 81)^2/131072\cdot 10^{13}$, $h = 8000 d - 27$) and $P_2$ ($H_3 = -2h/3375$, $H_4 = h^2(115200 d - 727)/455625000$, $h = 1125 d - 7$, with $727/115200 > 7/1125$).

### Step 3.2 (Denominator-Free 3D Integer Bernstein Certificates on $B_{P1}$ and $B_{P2}$)
To exclude full open neighborhoods around $P_1$ and $P_2$ without ever dividing by $D$, we eliminate only $e_5 = -(s_{0,0} + s_{0,4} e_4)/10$ from $S_0 = 0$ and work in 3D coordinates $(e_2, e_3, e_4)$ using exact pure-integer 3D Bernstein enclosures (`IntPoly3D`) against the necessary conditions $e_5 > 0$, $e_3^2 - 2 e_2 e_4 > 0$, $S_1 = 0$, $H_3 > 0$, $H_4 > 0$, $\operatorname{Disc}(F') > 0$, and $\Delta_5 = 0$:
- $B_{P2} = [0.3831, 0.3836] \times [0.0702, 0.0706] \times [0, 0.007]$: certified infeasible in `157` leaves ($\mathbb{R}$) / `151` leaves ($\mathbb{C}$).
- $B_{P1} = [0.36238, 0.36252] \times [0.05617, 0.05627] \times [0, 0.005]$: certified infeasible in `1283` leaves ($\mathbb{R}$) / `891` leaves ($\mathbb{C}$).
- *(Bound on $e_4$: by Newton's inequality $e_4 < e_3^2/(2 e_2)$, on $B_{P2}$ we have $e_4 < 0.0706^2/(2\cdot 0.3831) < 0.00651 < 0.007$, and on $B_{P1}$ we have $e_4 < 0.05627^2/(2\cdot 0.36238) < 0.00437 < 0.005$.)*

### Step 3.3 (Exact 3-Chart Blow-Up of $B_{P0} = [\frac{1}{4}-\frac{1}{128}, \frac{1}{4}+\frac{1}{128}] \times (0, \frac{1}{256}]$)
On $B_{P0}$, $s_{0,5} = 10$ and $s_{0,4} = -9 + 16 e_2 < 0$ strictly (certified on $B_{P0}$). By Newton's inequalities for five positive roots, $0 < e_4 < e_3^2/(2 e_2)$ and $0 < 10 e_5 < 4 e_4^2 / e_3 < e_3^3 / e_2^2$, so
$$\frac{S_{0,\text{lo}}}{2 e_2} < S_0 < \frac{S_{0,\text{hi}}}{e_2^2}, \qquad S_{0,\text{lo}} := 2 e_2 s_{0,0} + s_{0,4} e_3^2,\quad S_{0,\text{hi}} := e_2^2 s_{0,0} + e_3^3.$$
Splitting $B_{P0}$ into three exact rational charts:
- `P0-L` ($e_2 = \frac{1}{4} - t + 2 t \rho$, $e_3 = t\rho$, $t \in (0, 1/64], \rho \in [0, 2]$ covering $e_2 \le \frac{1}{4} + \frac{3}{2} e_3$): $S_{0,\text{lo}} / t^{\min} > 0$ in **1 leaf**.
- `P0-R` ($e_2 = \frac{1}{4} + t + 2 t \rho$, $e_3 = t\rho$, $t \in (0, 1/64], \rho \in [0, 2]$ covering $e_2 \ge \frac{1}{4} + \frac{5}{2} e_3$): $S_{0,\text{hi}} / t^{\min} < 0$ in **1 leaf**.
- `P0-mid` ($e_2 = \frac{1}{4} + r e_3$, $r \in [3/2, 5/2], e_3 \in (0, 1/256]$): $D / e_3 > 0$ in **1 leaf**, and $(\Delta_5 \neq 0 \lor N_4 \le 0 \lor e_3^2 - 2 e_2 e_4 < 0)$ in **10 leaves** each for $\mathbb{R}$ and $\mathbb{C}$.

### Rolle Coordinates & Exact Algebraic Factorizations
For any quintic with 5 distinct positive roots and $e_1 = 1$, Rolle's theorem gives 4 distinct roots of $F'$, hence $F'''(x) = 60 x^2 - 24 x + 6 e_2$ has 2 distinct roots $\implies e_2 < 2/5$, and setting $u := \sqrt{4 - 10 e_2} \in (0, 2)$ maps $F''(x) = 0$ to $x_{\pm} = (2 \pm u)/10$ and forces $e_3 = (4 - 3 u^2 + v u^3)/50$ with $v \in (-1, 1)$.

In $(u, v) \in (0, 2) \times (-1, 1)$, the lines $2 - 27 v^2 = 0$ ($v = \mp\sqrt{2/27}$) are precisely the `2+3`/`3+2` loci. Exact bivariate polynomial division by $D(u, v) = (-\frac{3}{5} + \frac{18}{5} u^2 - \frac{16}{5} u^4) + \frac{24}{5} u^3 v$ and $(2 - 27 v^2)$ yields the remarkable clean factorizations (all verified with zero remainder):
$$H_3 = \frac{u^6 (2 - 27 v^2)}{D} Q_3(u, v), \qquad H_4 = \frac{u^{12} (2 - 27 v^2)^2}{D^3} Q_4(u, v), \qquad \operatorname{Disc}(F) = \frac{u^{20} (2 - 27 v^2)^3}{D^5} Q_5(u, v),$$
where $Q_3 = (-1 + 10 u^2 - 8 u^4 + 8 u^3 v)/2500$ has **4 terms**, $Q_4$ has **17 terms**, and $Q_5$ (extracted from the $5\times 5$ Bézout determinant of $D F$ and $D F'$, sign-checked on $\prod_{k=1}^5(x-k)$ with $\operatorname{Disc} = +82944$) has **47 terms**. Consequently, on any box (even crossing $D = 0$ or $2 - 27 v^2 = 0$!):
- $H_3 \cdot \operatorname{Disc}(F) = \frac{u^{26} (2 - 27 v^2)^4}{D^6} Q_3 Q_5$: opposite signs of $Q_3$ and $Q_5$ exclude $H_3 > 0 \land \operatorname{Disc}(F) > 0$.
- $e_4 \cdot (e_3^2 - 2 e_2 e_4) = \frac{N_4 (D e_3^2 - 2 e_2 N_4)}{D^2}$: opposite signs of $N_4$ and $D e_3^2 - 2 e_2 N_4$ exclude $e_4 > 0 \land e_3^2 > 2 e_2 e_4$.
- $H_{4,\text{red}} = (2 - 27 v^2)^2 H_{4,\text{quot}}$ (`27` terms): $H_{4,\text{quot}} \le 0$ excludes $H_4 > 0$ right across $2 - 27 v^2 = 0$.

### Step 3.4 (4-Chart Toric Blow-Up of Corner $C = [\frac{31}{64}, \frac{33}{64}] \times [-1, -\frac{15}{16}]$ around $(0, \frac{1}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4})$)
Writing $u = \frac{1}{2} \pm t, v = -1 + dv$, the four exact charts covering $C \setminus \{(\frac{1}{2}, -1)\}$ — `B1` ($|u-\frac{1}{2}| \le \frac{1}{5} dv$), `B2` ($u-\frac{1}{2} \ge \frac{1}{5} dv$), `B3-low` ($0 \le dv \le 200 t^2$), and toric chart `B3-mid` ($t = \sigma w, dv = \sigma w^2$, $w \in (0, 5], \sigma \in (0, 1/200]$) — are each certified in **1 single leaf** for both $\mathbb{R}$ and $\mathbb{C}$ (`0.043s`).

### Step 3.4b (8-Chart Toric Blow-Up of Singular Point $P_3 = (\frac{1}{3}, \frac{1}{27}) \leftrightarrow (0, 0, \frac{1}{3}, \frac{1}{3}, \frac{1}{3})$)
At $(e_2, e_3) = (\frac{1}{3} + x, \frac{1}{27} + y)$ on $B_{P3} = [-\varepsilon, \varepsilon]^2$ ($\varepsilon = 1/2000$), $D < 0$ strictly (so $e_4 > 0 \iff N_4 < 0$ and $e_5 > 0 \iff N_5 < 0$). Along the tangent parabola $y = \frac{2}{3} x + s x^2$:
- $N_4 = -\frac{1}{27} x + O(x^2)$ forces $x > 0$; $N_5 = -\frac{1}{27}(s+1) x^2 + O(x^3)$ forces $s > -1$;
- $D^4 H_3 = -\frac{1 + 4 s}{729} x^2 + O(x^3)$ forces $s < -\frac{1}{4} = -0.25$;
- Yet $\Delta_{5,\mathbb{R}} = -\frac{145 + 595 s}{279936} x^3 + O(x^4)$ vanishes at $s = -\frac{29}{119} \approx -0.2437 > -\frac{1}{4}$, and $\Delta_{5,\mathbb{C}} = -\frac{47 + 194 s}{2187} x^3 + O(x^4)$ vanishes at $s = -\frac{47}{194} \approx -0.2423 > -\frac{1}{4}$!
Covering $B_{P3} \setminus \{(0, 0)\}$ by 8 exact rational charts (`S_W`, `S_N`, `S_S`, `S_E_lo`, `S_E_hi`, `E_inner`, `E_outer_pos`, `E_outer_neg` with $t = \sigma w, y = \frac{2}{3}\sigma w \pm \sigma w^2$) certifies infeasibility in `0.080s` for both $\mathbb{R}$ and $\mathbb{C}$.

### Step 3.5 (Exact Area-Partitioned 2D Pure-Integer Bernstein Quadtree on Complement)
Exact Bernstein range enclosures confirm that the four dyadic cutouts in $(u, v)$ around $P_2, P_1, P_3, P_0$ map strictly inside the certified $(e_2, e_3)$ boxes $B_{P2}, B_{P1}, B_{P3}, B_{P0}$, and exact rational arithmetic asserts
$$\operatorname{Area}(\text{11 complement strips}) + \operatorname{Area}(C) + \sum_{k=0}^3 \operatorname{Area}(B_{Pk}^{(u,v)}) = 4 = \operatorname{Area}([0, 2] \times [-1, 1]).$$
Every strip in the complement is certified infeasible by pure-integer 2D Bernstein arithmetic (`IntPoly2D`):
- **Real ($\beta = 1/2$):** `1188` leaves, max depth `13` (`2.296s`).
- **Complex ($\beta = 1$):** `1173` leaves, max depth `13` (`2.261s`).

---

## Corollary ($H_{\mathbb{R}}(5) = H_{\mathbb{C}}(5) = 7$)

Combining all 7 spectral partitions of $5$ (and smaller active ranks $\le 4$, where $H_{\mathbb{F}}(r) \le 6$):
- Flat `5`: consistent at all lengths.
- `1+4`, `1+1+3`, `1+2+2`: singleton pole bound $2s \in \{4, 6, 6\} < 7$ (`phase3/SPECTRAL-MULTIPLICITY-BOUND.md`).
- `2+3`: sharp horizon $7$ (`phase3/NEON-D5-2PLUS3-EXACT-7.md` + exact witness `phase3/NEON-D5-H-AT-LEAST-7.md`).
- `1+1+1+2`: excluded through $7$ by Theorem 2.
- `1+1+1+1+1`: excluded through $7$ by Theorem 3.

Hence $H_{\mathbb{R}}(5) = H_{\mathbb{C}}(5) = 7$. $\blacksquare$

---

## Independent check of the projection, lifting, and collision proofs

We independently audited the bundled `FIVE-QUARTIC-OBSTRUCTION.md`, `five_regular_cad.py`, and `COLLISION-FOUR-MARK-BOUND.md`, and the historical `five_regular_crosscheck.py` outside this companion (`collision_four_mark_bound.py` exited `0`, exact distances `10647/88975` and `1908/2177`):
1. **Normalization & bounds:** $0 < b = e_2 < 2/5$ strictly for five distinct positive roots with $\sum x_i = 1$; truncating $Q(t)$ to $G = [1, -1, b, -c]$ is exact through $t^3$.
2. **Open-interval root constancy:** Joint `strict=True` isolation of $Z(b, c)$ and all boundary factors (`pencil`, irreducible factors of $\operatorname{Disc}_x(\text{pencil}\cdot F)$ and $\operatorname{numer}(e)$) ensures that each midpoint $C = (\text{lo}+\text{hi})/2$ of a `Z`-only interval has the exact same positive-root count as the irrational root $c_*$, and `assert lo < hi` on `cuts` guarantees every open $b$-sector is sampled strictly between wall roots.
3. **Critical-fiber completeness:** Because `LC_c(Z)` is a nonzero rational constant, no vertical line lies in $Z = 0$ and no branch escapes to $c = \pm\infty$; by IFT, any admissible nonsingular point $(b_*, c_*)$ over a projected endpoint extends along an analytic arc entering an adjacent open $b$-sector (whether $Z_c \neq 0$ or $Z_c = 0 \neq Z_b$). The only remaining points satisfy $Z = Z_c = Z_b = 0$, whose $b$-projection divides $\gcd(\operatorname{Res}_c(Z, Z_c), \operatorname{Res}_c(Z, Z_b))$, yielding the exact 6 rational fibers $\{1/4, 1/3, 29/80, 3/8, 23/60, 2/5\}$ — matching one-to-one with our 6 geometric singularities ($P_0, P_3, P_1, C, P_2, u=0$)!
4. **Verdict:** Both the [projection and lifting proof](FIVE-QUARTIC-OBSTRUCTION.md) and our pure-Python zero-float Bernstein + toric blow-up proof are sound and completely independent (zero shared CAS/solver code).
