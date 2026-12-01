# An excluded neighborhood for five success eigenvalues

Suppose the ordered positive eigenvalues of the five-dimensional total success effect can be rescaled to lie within $10^{-16}$, coordinate by coordinate, of $(1,1,3,3,3)$. Over either the real or the complex field, any mark that passes the one-, two- and four-mark consistency tests at every horizon through seven must be proportional to the total effect. This includes splittings into five simple eigenvalues. The bound is conservative. It provides neither a practical noise tolerance nor an explanation for every small residual in a numerical search.

This question came from Anthropic Claude Fable 5.2’s search near the collision. On the [mixed five-level curve](MIXED-FIVE-PAIR.md), at $q=1/2$ the two low singletons merge at $1/4$ and the other three coordinates merge at $3/4$. [Google Gemini 4 Neon’s exact two-level calculation](NEON-D5-2PLUS3-EXACT-7.md) provides the starting obstruction. Here we derive its relevant three rows, then bound how far those rows can move under a perturbation. [Exact checks of the constants](collision_four_mark_bound.py)

## The three rows at the collision

Write $\beta=1/2$ for real and $1$ for complex sampling, and let $B$ denote the whitened mark. Subtract its mean share. For any putative survivor through seven, the one-mark identities imply zero trace on each eigenspace: clearing the distinct poles of the first tilted moment gives a polynomial of degree at most four, and the seven one-mark horizons force it to vanish. If $B\ne0$, scale it so the ratio of the centered second mark moment to the second success moment is $c_2=1$.

Use the eigenbasis of the perturbed success matrix $M$ to define $M_0$ as 1 on its first two coordinates and 3 on the other three. The clusters are separated, so each consists of whole eigenspaces; both diagonal blocks of $B$ have trace zero. Write $s_L=\operatorname{tr}(B_{LL}^2)$, $s_H=\operatorname{tr}(B_{HH}^2)$ and $N=\lVert B_{LH}\rVert_F^2$. For $C$ with five coordinates let $m_k(C)=[v^k]\det(I-vC)^{-\beta}$. At the collision use $U=\operatorname{diag}(1,1,u,u,u)$ and

$$P_k(u)=m_k(BU)-c_k m_k(U),$$

where $c_k=\mathbb E[X^k]/\mathbb E[W^k]$ at the actual spectrum, $W=g^*Mg$, $X=g^*M^{1/2}BM^{1/2}g$. The independent squared Gaussian magnitudes have gamma shape $\beta$ and unit scale. If $P_2$ vanishes identically its three coefficients give $(s_L,s_H,N)=(2+4\beta,3+9\beta,6\beta)$. Denote this ideal triple by stars.

The coefficients of $u^0,u^1,u^4$ in $m_4(BU)$ are
$$A=\beta(1+\beta)(s_L^2/8,\ s_LN/2,\ s_H^2/8).$$
Indeed $m_4=\beta^2[\operatorname{tr}((BU)^2)]^2/8+\beta\operatorname{tr}((BU)^4)/4$. This follows from $\operatorname{tr}(BU)=0$. In the dimension-two block $B_{LL}^2=(s_L/2)I$; in the traceless dimension-three block $\operatorname{tr}(B_{HH}^4)=s_H^2/2$ by the characteristic polynomial. These identities need no symmetry assumption on the mark and no third-moment test.

Let $D=(D_0,D_1,D_4)$ be the corresponding coefficients of $m_4(U)$, obtained from $[v^4](1-v)^{-2\beta}(1-uv)^{-3\beta}$. Write $E=(81,-108,1)$ for those coefficients of $(u-3)^4$. At the collision fourth-moment agreement through seven would force $P_4=\gamma(u-3)^4$, hence $A^*\in\operatorname{span}(D,E)$. In the maximum norm the exact distances to that plane are $10647/88975$ (real) and $1908/2177$ (complex). They follow by taking $|(D\times E)\cdot A^*|/\lVert D\times E\rVert_1$. Both distances exceed $0.1$.

Already this excludes arbitrarily close exact survivors by compactness. Centering by an affine shift and normalizing the Frobenius norm to one gives a compact sphere of nonscalar centered directions (equivalently choose traceless directions). On this sphere the finitely many centered test discrepancies are continuous in the eigenvalues and mark. A sequence of normalized survivors converging to the merged spectrum would therefore give a survivor there. The explicit radius below avoids relying on compactness alone.

## Bounding the perturbation

Let $\epsilon=\lVert M-M_0\rVert_{\rm op}\le 1/10$. The normalized second moment and the centered Gaussian identity give
$$
(1-\epsilon)^2\lVert B\rVert_F^2\le\operatorname{tr}(M^2)+\beta(\operatorname{tr}M)^2\le480.
$$
Thus $\|B\|_F<25$ and $|c_4|\le25^4$, since $|X|\le25W$. Put $W_t=M(I-tM)^{-1}$ and define $W_t^0$ using $M_0$. For $|t|\le1/8$ their norms are at most eight, and $\|W_t-W_t^0\|\le4\epsilon$. Define $\Delta_k(t)=m_k(BW_t)-c_k m_k(W_t)$ and analogously $\Delta_k^0$. The normalized Gaussian tilt gives these differences; multiplication by its analytic normalizer preserves the order of vanishing. Tests through seven imply the Taylor coefficients of $\Delta_k$ vanish through order $7-k$.

For any matrix $C$ of operator norm at most $R$,
$$
|\mathrm{d}m_k(C)[J]|\le {4+k\choose k} k R^{k-1}\|J\|_{\rm op}.
$$
To see this, expand the log determinant as $\beta\sum_{j\ge1}\operatorname{tr}(C^j)v^j/j$, use $|\operatorname{tr}C^j|\le5R^j$ and $|\mathrm{d}\operatorname{tr}(C^j)[J]|\le5jR^{j-1}\|J\|$. Compare coefficients with $(1-Rv)^{-5}$ and its derivative in $R$. The bound applies along the segment between the matrices at either spectrum for complex $t$. In the mark term take $R=200$ and $\|J\|\le100\epsilon$; in the total term take $R=8$ and $\|J\|\le4\epsilon$. It follows that $|\Delta_k-\Delta_k^0|\le E_k\epsilon$, with $E_2=10^6$ and $E_4=5\cdot10^{11}$.

At the merged spectrum $u=3(1-t)/(1-3t)=3+y$ and $P_k(3+y)=(1-t)^k\Delta_k^0(t)$. On $|y|=1/2$ the inverse $t=y/(6+3y)$ has $|t|\le1/9$ and $|1-t|^k<2$. By Cauchy's coefficient estimate and the vanishing at the true spectrum, the coefficient of $y^j$ in $P_k(3+y)$ has magnitude at most $2^{j+1}E_k\epsilon$ for $j\le7-k$.

For $P_2$ this bounds every coefficient in powers of $u$ by $100 E_2\epsilon$, using $y=u-3$. Since each raw quadratic coefficient is $\beta/2$ times the corresponding difference of block squared norms (with $2N$ in the middle), the errors in $s_L,s_H$ are at most $4\cdot10^8\epsilon$ and that in $N$ at most $2\cdot10^8\epsilon$. All three norms are at most 625. Substitution into $A$ gives $\|A-A^*\|_\infty<2\cdot10^{11}\epsilon$ for $\epsilon>0$; for the middle coefficient expand $s_L(N-N^*)+N^*(s_L-s_L^*)$ and use $N^*\le6$.

For $P_4$ subtract its leading multiple of $(u-3)^4$. The remaining cubic's coefficients in powers of $u$ have magnitude at most $600E_4\epsilon$. Therefore $A^*$ lies within $4\cdot10^{14}\epsilon$ of the plane. For $\epsilon\le10^{-16}$ this is at most $0.04$, below both exact distances. This contradiction proves the assertion. On the mixed curve rescale the eigenvalues by four; for $|q-1/2|\le0.01$ the resulting maximum error is at most $5|q-1/2|$. The explicit excluded interval therefore includes $|q-1/2|\le2\cdot10^{-17}$.

The calculation controls exact identities after fixing the scale of the nonscalar part of the mark. An arbitrarily weak physical contrast can make observed probability differences arbitrarily small. An independent reviewer recomputed the exact plane distances, the perturbation constants and the conversion from the complex contour bounds. Run `python3 -B phase3/collision_four_mark_bound.py` from the five-dimensional proof companion directory.
