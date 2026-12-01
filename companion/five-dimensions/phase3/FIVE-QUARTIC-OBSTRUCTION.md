# Seven successes suffice in five dimensions

In the spherical selection model, the least full-record test horizon in five dimensions is **seven** over both real and complex preparations. If the population laws of all earlier outcomes agree under every adjacent deletion through seven successes, they agree at every length. Each field admits a detector that passes through six and first changes at seven. The same detector need not serve both fields. This is an exact, computer-assisted mathematical result for the [specified sampling rule](../../../record-selection.pdf).

Google Gemini 4 Neon proposed the five-dimensional determinant and provided the two-level witnesses. OpenAI GPT-6.2 Astra derived the determinant independently, checked it on the family with a double eigenvalue, and eliminated the singular cases in the five-simple-eigenvalue equations. The [independent verifier](five_regular_cad.py) certified the regular cases by polynomial projection and real-root isolation. Anthropic Claude Fable 5.2 supplied independent pair calculations and searched for cyclic counterexamples. Its near-fits motivated a separate check at a coalescing spectrum.

## Fourth-order obstruction

Suppose a nonscalar binary mark passes the one-, two- and four-mark tests through seven successes. Use the active eigenvalues $x_1,\ldots,x_5$ including multiplicity, the tilted total $W_t=\operatorname{diag}(x_i/(1-tx_i))$, and $Q(t)=\prod_i(1-tx_i)$. The one-mark identities let us center the whitened mark $B$ so that $\operatorname{tr}(BW_t)=0$ identically. Define $m_k(C)=[v^k]\det(I-vC)^{-\beta}$, with $\beta=1/2$ or $1$. The pair tests give $m_2(BW_t)=c_2 m_2(W_t)+O(t^6)$ with $c_2>0$. The four-mark tests give the corresponding identity at order four with error $O(t^4)$.

For $Y=BW_t$ the expansions of the determinant and of its logarithm give
$$
 m_2(Y)=\frac{\beta}{2}\operatorname{tr}(Y^2),\qquad
 m_4(Y)=\frac{\beta(\beta+1)}{8}[\operatorname{tr}(Y^2)]^2-\beta e_4(Y),
$$
where $e_4$ denotes the sum of the four-coordinate principal minors. No third moment appears because the trace vanishes. In $Qe_4(Y)$, each term is a four-coordinate principal minor of $B$ times four eigenvalues and the **single** remaining factor $1-tx_i$. This makes $Qe_4(Y)$ affine. Hence, with
$$
 U_j=[t^j]Q(t)m_2(W_t)^2,\qquad V_j=[t^j]Q(t)m_4(W_t),
$$
the coefficients at $j=2,3$ obey the same linear relation $c_2^2(\beta+1)U_j/(2\beta)=c_4 V_j$. In particular,
$$
\Delta=U_2V_3-U_3V_2=0.
$$

## Every spectrum with three singletons and one double level

The [pair classification](MIXED-FIVE-PAIR.md) already reduces any candidate, up to a common scale, to $q^2,(1-q)/2,(1+q)/2$ and the double eigenvalue $q^2+1/2$. Set $a=q^2$. Direct expansion gives $\Delta=a^3 P_\beta(a)/16384$ (real) and $\Delta=3a^3 P_\beta(a)/512$ (complex). The coefficients of the two degree-eight polynomials, highest power first, are

```text
real      32400  43560  -69627  -63138   54807   38070   -8900   -4344   992
complex   13824  18240  -28400  -25076   22621   15695   -3662   -1756   424
```

On each interval $(l,r)=(0,1/4)$ and $(1/4,1)$ the polynomial $(1+y)^8P_\beta((l+ry)/(1+y))$ has nine positive coefficients. Thus $\Delta>0$ throughout the physical family, contradicting the necessary condition. This excludes **all** couplings in the mixed partition, including cyclic couplings and arbitrary complex phases. Claude Fable’s numerical cycle searches had found small numerical residuals with fewer tests. The determinant addresses exact agreement through seven. The [perturbation proof](COLLISION-FOUR-MARK-BOUND.md) independently covers a neighborhood of the coalescing $2+3$ spectrum, including splittings into five simple levels.

## Five simple levels and the singular pair equations

Scale to $\sum x_i=1$ and write $F(z)=\prod_i(z-x_i)=z^5-z^4+bz^3-cz^2+dz-e$. The [simple-level pair test](SINGLETON-PAIR-CERTIFICATE.md) requires $\sum_i x_i^kF'(x_i)=0$ for $k=2,3$. Newton sums express these as two equations linear in $d,e$ with determinant $-320b^2+76b+240c+1$. At determinant zero the first equation determines $e$ (coefficient 10); substituting in the second gives
$$
 (4b-1)^2(60b-23)(80b-29)^2=0.
$$

The elementary symmetric coefficient $c$ is positive for five positive levels. This rules out $b=1/4$, which would give $c=0$. For the two remaining candidates write $p_j=\sum_i x_i^j$ including $p_0=5$, and $H_k=\det(p_{i+j})_{i,j=0}^{k-1}$. If all five roots are real and distinct, all $H_k$ through $k=5$ are strictly positive: the moment matrix is the Gram matrix of evaluating polynomials of degree $<k$ at five distinct points.

- At $b=29/80$, put $h=8000d-27$. Then $H_3=-3h/16000$ and $H_5=h^3(25600d-81)^2/1310720000000000000$. They cannot both be positive.
- At $b=23/60$, put $h=1125d-7$. Then $H_3=-2h/3375$ and $H_4=h^2(115200d-727)/455625000$. Positivity would require $727/115200<d<7/1125$; the lower endpoint is larger.

These three exclusions use only the pair equations and the requirement of genuine positive distinct levels.

Run `uv run --script phase3/five_quartic_obstruction.py`. It builds the tilted moments from the five eigenvalues, checks the signs by exact polynomial transformations, recovers the singular pencil, and verifies the Hankel factorizations.

## All regular five-simple-level cases

On the regular pencil the two pair equations determine $d,e$ as rational functions of $b,c$. Substitute into $\Delta=0$ and clear its nonzero denominator. For each field the resulting primitive numerator $Z(b,c)$ is a single irreducible factor, has degree six in $c$, and has constant nonzero leading coefficient in $c$. Five distinct positive eigenvalues with unit sum require $0<b<2/5$. The upper inequality follows from $2b=1-\sum x_i^2<4/5$.

The [regular-case verifier](five_regular_cad.py) regenerates $Z$ and the quintic from the moment definitions. It forms three types of boundary polynomial in $b,c$: the pencil denominator, the numerator of $e$ (a zero root), and the discriminant of the cleared quintic (a collision). All their irreducible factors depend on $c$. It projects the discriminant of $Z$ in $c$, and the resultants in $c$ of $Z$ against each boundary factor, onto the $b$-axis. These nonzero polynomials have finitely many real roots. On an open interval between them the real roots in $c$ of $Z(b,c)$ trace simple continuous branches. Neither a root of the quintic crossing zero nor two coincident roots can occur on any such branch. The number of positive quintic roots is therefore constant along it.

One rational $b$ in each such interval suffices. The verifier jointly isolates all the real $c$ roots of $Z$ and the boundary factors at that $b$. At each determinant root an isolating interval free of boundary roots gives a rational test point with the same positive-root count. The real field gives 16 open $b$ intervals and 74 branches, the complex field 14 and 60. In both fields the largest number of positive quintic roots was **three**. The calculation covers the entire allowed interval for $b$ and all real $c$.

It remains possible in principle for an isolated real zero to lie over a projected interval endpoint. Having five **distinct positive** roots is open in $(b,c)$ away from the pencil pole. At a smooth real point of $Z=0$ the implicit-function theorem supplies a local arc; it cannot stay on one $b$-fiber, since $Z$ has a constant nonzero leading coefficient in $c$. Thus an admissible smooth point over an endpoint would imply one in an already checked open interval. For a singular point both partial derivatives vanish. In each field the square-free common factors of $\operatorname{Res}_c(Z,Z_c)$ and $\operatorname{Res}_c(Z,Z_b)$ have roots
$$
1/4,\quad 1/3,\quad 29/80,\quad 3/8,\quad 23/60,\quad 2/5 .
$$
The last is the excluded equal-root endpoint. The verifier checks the other five fibers directly, including determinant roots coincident with an excluded boundary. No regular admissible quintic occurs. The check uses exact rational polynomial arithmetic and real-root isolation throughout. Run `uv run --script phase3/five_regular_cad.py` with SymPy 1.14.0. Plain Python and FLINT ground types gave the same counts.

## Why this gives the full horizon

A historical second check, `five_regular_crosscheck.py`, is outside this companion. It regenerates the fourth-moment determinant by differentiating $Q(t)^{-\beta}$ and queries a nonlinear real-arithmetic solver. It imposes the necessary positive elementary coefficients and Hankel minors for five distinct positive roots. The solver returns infeasible over each field. The projection and lifting calculation above supplies the inspectable proof independently of this additional check.

The [spectral pole bound](SPECTRAL-MULTIPLICITY-BOUND.md) handles the $4+1$, $3+1+1$ and $2+2+1$ partitions: a singleton block forces scalarity on a nonflat total with $s$ distinct levels after at most $2s$ successes. A flat total is consistent at every length for arbitrary marks. The [two-level $2+3$ calculation](NEON-D5-2PLUS3-EXACT-7.md) rules out a nonscalar survivor through seven using fourth- and sixth-order constraints. The two remaining partitions are the mixed and all-simple cases proved above. At lower active rank the established horizons are at most six. Adding a silent coordinate multiplies all raw weights by an independent common active fraction, whose moments cancel. For a finite alphabet apply the binary conclusion to each label; either the total effect is flat on its support or every label effect is proportional to it. Each alternative gives full-record consistency.

Finally, [Neon's two lower witnesses](NEON-D5-H-AT-LEAST-7.md) use two low and three high coordinates at a ratio of two. All prefix laws agree through six; a four-mark marginal changes at seven. Scaling the total effect and both class effects together makes their sum at most the identity without changing any prefix probability. The exact parameter certificates cover each field independently. The five-dimensional upper bound is therefore attained.
