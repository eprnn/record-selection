# An explicit upper bound on how long selection can remain hidden

In the spherical record model, let \(H_{\mathbb F}(d)\) be the least successful block length such that agreement under every adjacent deletion through that length guarantees agreement at all lengths. The earlier polynomial-ideal proof established existence for each fixed dimension and finite alphabet. The following argument supplies a computable bound. Fable independently reviewed the recurrence and proposed exchanging the two sphere dimensions, which improves the universal bound. All comparisons here concern exact probabilities.

**Theorem.** Work on the support of the total positive effect \(M\), of dimension \(d\). Let \(s\ge2\) be its number of distinct positive eigenvalues and \(r\) the smallest multiplicity. For real or complex vectors, every finite alphabet satisfies the implication by length
\[
 sr(d+1)\;\le\; d(d+1).
\]
If an eigenspace is one-dimensional, \(2s\) suffices. For a block of dimension \(r\) satisfying \(2(r-1)<d\) and \(\beta(d-r)\) integral, the alternative bound \(sr(d-r+1)\) holds, where \(\beta=1/2\) in the real case and \(1\) in the complex case. For \(s=1\) there is agreement at every length. The uniform bound also covers ranks below ambient dimension.

### 1. A finite prefix determines moments under every Gaussian tilt

Fix one mark with effect \(0\le A\le M\); combining the other marks into one outcome preserves every deletion equality. Write \(B=M^{-1/2}AM^{-1/2}\) on the support. Let \(g\) have density proportional to \(e^{-\|g\|^2}\), put \(y=M^{1/2}g\), \(W=y^*y\), \(X=y^*By\). The Gaussian radius cancels in each ratio of homogeneous moments. Silent coordinates cancel in the same way. Deleting down to a prefix of \(k\) copies of this mark gives one value \(c_k\) at every tested length \(n=k,\ldots,H\), hence
\[
 \mathbb E[X^kW^{n-k}]=c_k\mathbb E[W^n].
\]
Under the tilt \(e^{tW}/\mathbb E[e^{tW}]\), the difference between the normalized \(k\)th moments of \(X\) and \(c_k\) times the corresponding moment of \(W\) vanishes at zero through derivative \(H-k\). Indeed the unnormalized derivatives vanish to that order, and the normalizer is nonzero at zero.

On eigenspace \(a\), the Gaussian scale after tilting is proportional to \(w_a=\lambda_a/(1-t\lambda_a)\). Gaussian contraction expresses each moment as a homogeneous polynomial of degree \(k\) in these scales. Multiplication by \(\prod_a(1-t\lambda_a)^k\) gives a polynomial of degree at most \(k(s-1)\). Thus \(H\ge sk\) makes the tilted identity exact as a rational function.

Taking \(t\to-\infty\) equalizes all the scales and gives \(c_k=\mathbb E[(u^*Bu)^k]\) for a uniform unit vector in dimension \(d\). At the formal pole \(1/\lambda_a\), multiply the identity by \((1-t\lambda_a)^k\) before taking the limit. Only terms supported entirely in block \(a\) survive. The common nonzero radial factor cancels and gives \(c_k=\mathbb E[(v^*B_{aa}v)^k]\) in dimension \(r_a\). This step also works at an interior eigenvalue. If any \(r_a=1\), the block law is a point mass. Matching its first two moments forces zero full variance and hence \(B=cI\). This proves the \(2s\) bound.

### 2. A finite number of moments identifies two candidate spherical laws

Write \(P(t)=\det(I-tB)\), \(R(t)=\det(I-tB_{aa})=\sum_{j=0}^r p_jt^j\) for a smallest block, and \((v)_n\) for the rising factorial, with \((v)_0=1\). If \(m_n\) denotes the full sphere moment, Gaussian integration in eigen-coordinates gives
\[
 A(t)=P(t)^{-\beta}=\sum_{n\ge0}a_nt^n,\qquad
 a_n=(\beta d)_n m_n/n! .
\]
The same identity holds for the smaller block. The squared coordinate weights have a Dirichlet distribution. The complex shadow literature gives determinant moment formulas, and the real shadow literature relates the law to Dirichlet weights and generalized splines. [Dunkl et al., complex numerical shadows](https://arxiv.org/abs/1010.4189) · [Dunkl et al., real numerical shadows](https://arxiv.org/abs/1409.4941)

Set \(b_n=a_n(\beta r)_n/(\beta d)_n\), the candidate smaller-block coefficients. The true sequence for \(R^{-\beta}\) solves \(R f'+\beta R'f=0\), or at order \(n\ge1\)
\[
 \sum_{j=0}^{\min(n,r)}p_j(n-j+\beta j)b_{n-j}=0 .
\]
Its coefficient on \(b_n\) is \(n\), so its initial value 1 determines every term.

Let \(\theta=t\,d/dt\), and define
\[
 Q_j(x)=(x+\beta j)(x+\beta r+j-r)_{r-j}(x+\beta d)_j,\qquad
 L(A)=\sum_{j=0}^rp_j t^j Q_j(\theta)A .
\]
At degree \(n\) its coefficient is the candidate recurrence residual multiplied by \((\beta r+n-r)_r(\beta d)_n/(\beta r)_n\). To see this directly for \(j\le n\), split \((\beta r+n-r)_r\) into factors of lengths \(r-j,j\), then cancel \((\beta r+n-j)_j\) against the ratio of \((\beta r)_n\) and \((\beta r)_{n-j}\). This is valid even if the first factor vanishes at startup. For \(n\ge r\) the multiplier is strictly positive.

Each \(Q_j\) has degree \(r+1\). Write \(\theta^k A=A N_k/P^k\), with \(N_0=1\). The recurrence
\[
 N_{k+1}=P\theta N_k-(\beta+k)(\theta P)N_k
\]
shows \(\deg N_k\le kd\). Consequently \(P^{r+1}L(A)/A\) is a polynomial of degree at most \(K=d(r+1)+r\). If the first \(K\) moments agree, its coefficients in degrees zero through \(K\) all vanish. The polynomial is zero. For \(n>K\) the multiplier is nonzero, so induction in the small-block recurrence gives agreement at every order. Equality of compactly supported moments determines the distribution.

### 3. A smaller block rules out a nonconstant full distribution

For a nonconstant Hermitian form, the lower- and upper-endpoint tail probabilities scale as \(\epsilon^{\beta(d-m_\pm)}\), where \(m_\pm\) are the extreme multiplicities. The distance to an endpoint is bounded above and below by constants times the squared projection off its eigenspace, a beta random variable. Equality with the smaller shadow implies \(d-m_\pm\le r-1\) at both ends. The two full endpoint eigenspaces are disjoint, giving \(d\le2(r-1)\). The smallest block obeys \(r\le d/2\) for \(s\ge2\), a contradiction. Thus each \(B\) is scalar. Every mark has a constant conditional share, which gives agreement at all lengths. Finally \(sr\le d\) and \(s\le d\) give the stated quadratic bound. [Written endpoint proof](../../../record-selection.pdf)

### Fable's improvement by exchanging the dimensions

The preceding direct numerator estimate yields \(H\le s[d(r+1)+r]\). Shift both shadows by the same constant so their matrices are invertible. Equality of their first \(K\) moments is preserved by the binomial theorem. For full characteristic polynomial degree \(d\), expand at large negative \(t\). The power \(A(t)\) is proportional to \((-t)^{-\beta d}\) times a convergent series in \(1/t\), taking a common positive shift so all eigenvalues are positive. On this expansion the factor \((\theta+\beta d)_j\) in \(Q_j(\theta)\) kills the terms of relative degrees \(0,\ldots,j-1\). Thus \(t^j Q_j(\theta)A/A=O(1)\) and the cleared polynomial degree is at most \(d(r+1)\). Now apply the recurrence construction with source dimension \(r\) and target dimension \(d\). Its degree is at most \(r(d+1)\). If those moments match, the target recurrence propagates the equality at every later index. Since \(sr\le d\), the resulting universal ceiling is \(d(d+1)\). The implementation checks the sharpened degree estimate in both directions on the 18 exact cases.

### A shorter bound when the derivative order is integral

For this paragraph write \(P_d(z)=\det(zI-B)\) and \(P_r(z)=\det(zI-B_{aa})\). The sphere law of \(Y\) in dimension \(j\) satisfies \(\mathbb E[(z-Y)^{-\beta j}]=P_j(z)^{-\beta}\) for real \(z\) above the support. If \(m=\beta(d-r)\) is an integer, differentiate the small-block transform \(m\) times and divide by \((-1)^m(\beta r)_m\). It becomes \(V/P_r^{\beta+m}\), with \(V\) monic of degree at most \(m(r-1)\). Its expansion now has the same dimension weight as the full transform. With \(b=1/\beta\), raise both expressions to the integer power \(b\). Clearing denominators compares the two monic polynomials \(P_r^{1+bm}\) and \(P_d V^b\), each of degree \(K'=r(d-r+1)\). Matching moments through \(K'\) makes their difference \(O(z^{-1})\) at infinity, hence zero. Positivity for large real \(z\) fixes the root when undoing the power. The endpoint argument applies if \(2(r-1)<d\).

For four active dimensions these estimates give \(H\le8\) in the singleton cases and \(H\le12\) in the remaining nonflat partition \(2+2\). The witnesses and these estimates originally gave \(6\le H_{\mathbb R}(4),H_{\mathbb C}(4)\le12\). The later exact result is \(H_{\mathbb R}(4)=H_{\mathbb C}(4)=6\). [Four-dimensional proof and review](HORIZON-RESULTS.md)

### Checks, interpretation and objections

A historical verifier, `spectral_multiplicity_bound.py`, is outside this companion. It independently expands the determinant factors and reconstructs the entire numerator through three orders beyond its degree in 18 cases. These include equal and singular spectra, negative centered eigenvalues, half-integral gaps, and a pair sharing two moments before the third separates them. In 14 compatible cases the degree of the shortcut polynomial identifies the first unequal moment or certifies equality. Six direct determinant calculations include real off-diagonal and complex phase-bearing effects, comparing a repeated and a simple pole with the full-space limit.

A historical Lean check outside this companion covers the Euler numerator degree induction, the coarse degree estimate for the cleared operator, the finite product that kills each low order at infinity, the zero-polynomial step, and the arithmetic in the uniform bounds. The cancellation at infinity giving Fable’s improved degree bound has a written proof. The Gaussian reduction, coefficient recurrence, distributional uniqueness and tail argument are written proofs. Historical priority, the optimal dependence on dimension, and stability under experimental error remain open.

A conventional device drawing one common latent direction per block and accepting only blocks whose trials all succeed generates exactly the same mark law. The theorem measures how long the selection rule can leave that mark law unchanged.
