# Which five-dimensional spectra can hide a pair change until success eight?

**24 November follow-up.** The [completed five-dimensional proof](FIVE-QUARTIC-OBSTRUCTION.md) establishes a sharp full-record horizon of seven over both fields. The pair-only results below describe a different observable.


Consider a total success effect with four distinct positive eigenvalues on five active coordinates. One eigenvalue occurs twice. Require every one-mark and two-mark marginal to stay the same at each record length that contains it, up to seven successes. We classify the spectra that allow a nonscalar mark to pass these tests. At the same spectrum a complex spherical preparation can pass a test that every nontrivial real spherical preparation fails.

Up to an overall positive scale, the singleton eigenvalues and double eigenvalue must be

$$
q^2,\quad (1-q)/2,\quad (1+q)/2;\qquad u=q^2+1/2,
\qquad 0<q<1,\quad q\ne 1/2.
$$

Write $\beta=1/2$ for the real sphere and $\beta=1$ for the complex sphere. On this curve a nonscalar mark exists **if and only if**

$$
d_u=2+4\beta-(1+\beta)\left[\frac{2(1-q^2)}{1+2q^2}\right]^2\ge0.
$$

Every such mark passing the tests has a pair discrepancy at eight. There is a construction for each admissible spectrum in which every odd centered moment vanishes. For $q=1/4$ the four distinct eigenvalues are $1/16,3/8,9/16,5/8$, with $9/16$ doubled. The required squared norm $d_u$ is $-1/6$ over the reals and $4/9$ over the complex field. The complex example already changes a four-mark probability at the fifth success. Our result concerns the pair marginal. At the time of the pair classification the worst-case full-record horizon was bounded between seven and eight. [Earlier single-level and double-level pole tests](SINGLETON-PAIR-CERTIFICATE.md) · [Exact verifier](mixed_five_pair_check.py)

## Why only one family of eigenvalues survives

Let $x_i$ denote the four ordered distinct eigenvalues, $r_i$ their multiplicities and $F(z)=\prod_i(z-x_i)$. Use the Gaussian representation from the [spectral bound](SPECTRAL-MULTIPLICITY-BOUND.md). For standard independent coordinates with squared magnitudes of gamma shape $\beta$ and unit scale, let $W=g^*Mg$, $X=g^*M^{1/2}BM^{1/2}g$. Subtract the common mean share from the whitened mark $B$. The one-mark conditions force each diagonal block $B_{ii}$ to have trace zero: the tilted first-moment difference, after clearing its four poles, has degree at most three and the horizon conditions force it to vanish identically. If $B$ is nonzero, rescale it so $\mathbb E[X^2]=\mathbb E[W^2]$. Scaling or shifting back preserves the deletion equalities. A sufficiently small positive contrast makes the two effects physical.

Under the normalized tilt by $e^{tW}$ let $w_i=x_i/(1-tx_i)$. The centered second-moment difference divided by $\beta$ is

$$
\Delta(t)=\sum_i D_i w_i^2+2\sum_{i<j}(e_{ij}-\beta r_i r_j)w_iw_j,
\quad D_i=\operatorname{tr}B_{ii}^2-r_i(1+\beta r_i),\quad
e_{ij}=\lVert B_{ij}\rVert_F^2.
$$

This follows by taking second derivatives of the Gaussian determinant. The pair tests through seven require a zero of order at least six at $t=0$. Multiplication by $\prod_i(1-tx_i)^2$ gives a polynomial of degree at most six. With $z=1/t$ this is equivalent to $\Delta(1/z)/z^2=\gamma/F(z)^2$ for some constant $\gamma$. At each singleton $D_i=-(1+\beta)$, so comparison of the double-pole coefficients yields

$$
\gamma=-(1+\beta)x_i^2F'(x_i)^2<0.
$$

In particular the zero has order exactly six, giving a pair change at length eight. All three singleton magnitudes $|x_iF'(x_i)|$ agree. The sign alternates across the four nodes, and the two largest nodes cannot both be singletons: $x_4|F'(x_4)|>x_3|F'(x_3)|$. Thus the double node is third or fourth.

Call the two singletons of common derivative sign $b,c$, with $b<c$, and the remaining singleton $a$. Scale so $b+c=1$ and put $p=bc$. For $G(z)=zF(z)$ the expansion of $1/G(z)$ at infinity gives $\sum_{G(y)=0}y^k/G'(y)=0$ for $k=1,2,3$. The terms at zero vanish. The derivative at $u$ has the same sign as at $a$, so $(1-a,1-2p-a^2,1-3p-a^3)$ is a positive multiple of $(u,u^2,u^3)$. In particular $0<a<1$. Eliminating $u$ factors the resulting equation as

$$
-4\bigl(p-a(1-a)\bigr)\bigl(p-(1-a)/4\bigr)=0.
$$

The first root makes $a=b$ or $a=c$. The second gives $u=1/2+a$, and setting $q=\sqrt a$ gives the displayed family. Direct substitution yields $bF'(b)=cF'(c)=-aF'(a)$ and $|bF'(b)/(uF'(u))|=2(1-q^2)/(1+2q^2)$. The endpoints and $q=1/2$ introduce zero eigenvalues or collisions. Matching the double pole at $u$ now forces $\operatorname{tr}B_{uu}^2=d_u$.

## Constructing physical marks

It remains to show that a nonnegative $d_u$ suffices. Set $D_i=\gamma/(x_iF'(x_i))^2$. Compare the simple poles in the same identity to obtain the row equations

$$
\sum_{j\ne i}\frac{e_{ij}x_ix_j}{x_i-x_j}=g_i,\qquad
g_i=\beta\sum_{j\ne i}\frac{r_i r_j x_ix_j}{x_i-x_j}
       +\frac{\gamma}{2}\operatorname{Res}_{z=x_i}F(z)^{-2}.
$$

The $g_i$ sum to zero. Let $f_k=-\sum_{i\le k}g_i$. In each lower cut the first sum leaves only strictly negative crossing terms. The partial sum of residues in that cut is positive. At the first node this follows by differentiating $\prod_{j>1}(x_j-z)^{-2}$; at the third cut it follows by negating the last residue. For the middle cut put $a_0=x_1$, $b_0=x_2$, $h=b_0-a_0$, $J(z)=[(x_3-z)(x_4-z)]^{-2}$. The two residues sum to

$$
\frac{J'(a_0)+J'(b_0)}{h^2}-\frac{2[J(b_0)-J(a_0)]}{h^3}>0.
$$

Indeed $J'''>0$ on this interval, so the trapezoid strictly overestimates the integral of $J'$. Since $\gamma<0$, every $f_k>0$. Connect consecutive representatives of the four levels with squared edge weights $f_k(x_{k+1}-x_k)/(x_kx_{k+1})$. Attach the second coordinate of the repeated level to its representative with squared weight $d_u/2$, omitting the edge at equality. The resulting real symmetric matrix has the required squared block norms and solves all the row equations. Both sides of the rational identity have the same principal parts and vanish at infinity. Flipping alternating signs on the graph fixes $W$ and negates $X$.

The verifier expands the full Gaussian determinant using the matchings of that graph. It uses rational arithmetic on $q=1/4,1/3,2/3$ and both fields. With $M$ scaled by $1/2$ and effects $M^{1/2}(I\pm B/16)M^{1/2}/2$, it checks strict positivity by the Frobenius bound. For each of the five admissible cases it finds constant pair probabilities through seven, a pair change at eight, and a four-plus change at five. For example the complex $q=1/4$ four-plus probability changes by $-30481184059/2710382135232430080$ from four to five successes. Other realizations on the same spectra can have different fourth and sixth moments.

Run `python3 -B phase3/mixed_five_pair_check.py` from the five-dimensional proof companion directory. This classification uses the stated spherical preparation and the given selection rule. The dimension and field refer to that mathematical model.

## Every tree in this construction reveals a change at five

Fix any admissible $q$ and either field. For the ordered adjacent-edge construction above, recording four plus marks always gives a strictly smaller probability when one further success is required. Thus the entire family has first full-record failure at five. This covers the admissibility boundary $d_u=0$. This tree argument leaves other coupling graphs undecided.

Here is a polynomial certificate over the full parameter interval. With the Gaussian tilted by $e^{tW}$, put $y_e(t)=e_{ij}w_i(t)w_j(t)$ for each edge between coordinate representatives $i,j$, including the internal edge. Let $A(t)=\sum_e y_e(t)$ and $C(t)=\sum_{e,f\text{ disjoint}}y_e(t)y_f(t)$, taking each unordered pair once. The generating determinant on this tree is $1-A(t)v^2+C(t)v^4$. Consequently

$$
N(t)=\mathbb E_t[X^4]/4!=\beta(\beta+1)A(t)^2/2-\beta C(t).
$$

Let $D_j=\mathbb E[W^j]/j!$ at zero tilt. The derivative of $\mathbb E_t[W^4]/4!$ at zero equals $5D_5-\beta(\sum_i x_i)D_4$, with coordinates counted with multiplicity. The sign of the fourth-moment ratio derivative at zero is the sign of

$$
V=N'(0)D_4-N(0)\bigl(5D_5-\beta(\sum_i x_i)D_4\bigr).
$$

The [exact sign verifier](mixed_five_tree_quartic.py) constructs this rational function separately on $0<q<1/2$ and $1/2<q<1$, since the order of the four different levels changes there. On both branches its denominator is a positive constant times $(2q+1)^2$, with an additional $(1-q)^2$ on the lower branch. After removing a factor $q^2$ on the lower branch, the numerator is a degree-22 polynomial $P$. On each interval $(l,r)$ all 23 coefficients of $(1+y)^{22}P((l+ry)/(1+y))$ are strictly negative. The map covers the interval as $y$ ranges over the positive real line. The computation uses rational arithmetic throughout and never divides by $d_u$.

It follows that $\mathbb E[X^4 W]/\mathbb E[W^5] < \mathbb E[X^4]/\mathbb E[W^4]$. Every lower centered term in the four-plus probability is constant from horizon four to five, so any nonzero physical contrast gives the stated strict decrease. An independent referee integrated the squared Gaussian coordinates and the edge signs or phases, then counted the real roots of the resulting numerators using Sturm's theorem. The four branch/field combinations gave the same negative sign throughout.

Reproduce the four polynomial sign certificates with `uv run --script phase3/mixed_five_tree_quartic.py` (SymPy 1.14.0).
