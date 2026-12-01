# Rank-four proof companion

See [the manuscript section](rank-four.tex) for the spherical model and both witnesses. Run the independent exact-rational replay from this directory.

    python3 -I -S -B replay.py

The replay uses only the Python standard library. The [expected output](replay.txt) is a receipt. The script constructs the moment series and does not read the receipt or any archived intermediate values.

## Full-word comparisons

Replacing a Haar vector by an isotropic Gaussian multiplies each homogeneous moment of degree \(2n\) by the same positive radius moment, so it leaves \(Q_n\) unchanged. The real Gaussian has coordinate variance \(1/2\), and the complex Gaussian has density proportional to \(\exp(-|z|^2)\) in each coordinate. Both give scale-one gamma squares with shape \(\beta=1/2\) and \(1\), respectively. Restricting to \(\operatorname{supp}M\) cancels the independent moment of the squared projection. Flat active \(M\) weights the active direction uniformly in every selected cohort.

Agreement of full words descends to every binary collapse and to every prefix. Conversely, for a binary instrument with shares \((1\pm cX/W)/2\), a prefix of length \(m\) in the \(n\)-success cohort is the expectation, under the \(W^n\) reweighting, of a polynomial in \(X/W\) of degree at most \(m\). Its coefficients are fixed by the label word and \(c\). Thus matching the ratios \(r_{n,k}\) for \(0\le k\le m\) matches the full word law at that length. For both lower witnesses the involution negating the first two coordinates preserves \(W\) and negates \(X\). All odd ratios vanish. The probability of two plus labels is \(1/4+c^2r_{n,2}/4\). A strict pair gap at six forces the full \(6\to5\) comparison to fail.

## Exact lower witnesses

Let \(D\) be the off-diagonal bipartite mark in the section, \(u_{ij}=|D_{ij}|^2\), and \(T=\operatorname{Re}(D_{13}D_{24}\overline{D_{14}D_{23}})\). Use indeterminates \(t,v\) for the success and mark arguments. Expanding the determinant gives
\[
 \det(I-tM_0-vD)=d(t)+v^2e(t)+v^4L,
\]
where \(a_i(t)=1-t\lambda_i\) and
\[
 d(t)=\prod_i a_i(t),\qquad
 e(t)=-\sum_{ij\in\{13,14,23,24\}}u_{ij}\prod_{k\ne i,j}a_k(t),\qquad
 L=u_{13}u_{24}+u_{14}u_{23}-2T.
\]
A term with two edge factors comes from a transposition and the two untouched diagonal entries. The term in \(v^4\) is the determinant of \(D\), the absolute square of the determinant of its two-by-two off-diagonal block.

Gaussian integration gives the joint moment generating function as this determinant to the power \(-\beta\) near the origin. Its coefficients in \(v^0,v^2,v^4\) are
\[
 d^{-\beta},\qquad
 -\beta e\,d^{-\beta-1},\qquad
 \frac{\beta(\beta+1)}2 e^2d^{-\beta-2}-\beta Ld^{-\beta-1}.
\]
For \(r_{n,k}\), the coefficient at \(t^{n-k}\) of the \(v^k\) term carries the factor \(k!(n-k)!\). Its denominator is \(n![t^n]d^{-\beta}\). To generate the one-variable series \(g=d^\alpha\), compare coefficients in \(d g'=\alpha d'g\), starting with \(g_0=1\). This gives \(ng_n=\sum_{j=1}^{n}((\alpha+1)j-n)d_jg_{n-j}\), with \(d_j=0\) above the degree.

**Real witness.** The pair coefficients are affine in \(\xi\), and the replay obtains \(8,8,8,8,572425384/71560805\) at both endpoints. These are therefore the pair values throughout the interval. Positivity of the squared edges holds throughout by affinity. The negative fourth edge gives \(T=-\sqrt{P}\) with \(P=\prod_{ij}u_{ij}\). Write the fourth gap as \(A+BT\) using the preceding coefficient formula. At both endpoints \(A<0\), \(B<0\). The replay compares the squares of the two opposite-sign terms. The exact values of \(A^2-B^2P\) are
\[
 \frac{112944524920265013504}{463208369600745015625}
       \quad(\xi=400),\qquad
 -\frac{70354192960509696}{192923102707515625}
       \quad(\xi=500).
\]
Thus the gap is negative at 400 and positive at 500. The intermediate value theorem supplies a real root in the positive interval. Its location and uniqueness are unnecessary.

**Complex witness.** For the stated squared edges the fourth gap is affine in \(T\) with nonzero coefficient. Setting it to zero gives \(T=-251930329112/3433\). The exact ratio \(T^2/P=80955217763368156516/110016320849827935075<1\) ensures the prescribed modulus admits such a phase. The exact pair values are \(40,40,40,40,5948839864/148725067\).

## Upper-bound algebra

The tilted difference has a zero of order \(7-k\) because its unnormalized derivatives are the moment equalities at lengths \(k,\ldots,6\). The positive normalizer at zero preserves that order. The moments are degree-\(k\) polynomials in the tilted scales by Gaussian integration. At a pole, multiplication by \((1-t\lambda_a)^k\) selects the degree-\(k\) term entirely supported inside block \(a\). The positive block radial factor cancels. At negative infinity all scales become asymptotically equal, so the common radial factor cancels from the full spherical moment.

For four simple levels and centered \(B\), the pole limit of the second tilted difference multiplied by \((1-t\lambda_i)^2\) is \(-c_2(\beta)_2\lambda_i^2\), since the singleton block of \(B\) is zero. On the numerator side evaluating \(t^5(a+bt)\) at \(1/\lambda_i\) and dividing by the remaining three squared factors gives \((a\lambda_i+b)/F'(\lambda_i)^2\). The advertised bound on \(y_4/y_3\) follows by cancelling their common difference factor. All remaining ratio factors exceed one. Multiplying by the positive chord weight and adding the positive term involving \(y_2\) gives strict nonaffinity. If \(c_2=0\), the second moment at zero tilt vanishes under a full-support Gaussian. The centered quadratic form therefore vanishes everywhere.

For \(2+2\), the second moment of a nonzero centered mark is positive. Matching the two traceless blocks forces their eigenvalues to be \(\pm\sigma\) for the same \(\sigma>0\). Rescale to \(J=\operatorname{diag}(1,-1)\). Matching \((2+N)/(2(4\beta+1))=1/(2\beta+1)\) gives \(N=4\beta/(2\beta+1)\). With the \(T_j\) in the section, \(T_1=0\). The block third moments are zero, so
\[
 T_3=3w_1^2w_2\operatorname{tr}(JCC^*)+
       3w_1w_2^2\operatorname{tr}(JC^*C)=0.
\]
The ratio \(w_2/w_1\) is nonconstant under tilt, so both traces vanish. This gives the two equalities of paired moduli. The coefficient of \(w_1^2w_2^2\) in \(T_4\) is
\[
 4\operatorname{tr}(JCJC^*)+2\operatorname{tr}((CC^*)^2).
\]
Equal paired moduli give \(16|C_{11}|^2-4N\) for the first term. The diagonal entries of \(CC^*\) are both \(N/2\), giving \(N^2+4|(CC^*)_{12}|^2\) for the second. This proves the nonnegative correction.

The fourth numerator divided by \(4!\) is \(\beta^2T_2^2/8+\beta T_4/4\). The denominator divided by \(4!\) is \([v^4](1-w_1v)^{-2\beta}(1-w_2v)^{-2\beta}\). Dividing both by \(w_1^2w_2^2\) and putting \(x=w_2/w_1+w_1/w_2-2\) gives
\[
\begin{array}{c|c|c}
 & U(x)&V(x)\\ \hline
 \mathbb R&9/4+\delta/8+(9/4)x+(3/8)x^2&5+5x+x^2\\
 \mathbb C&25/3+\delta/4+(20/3)x+x^2&35+28x+5x^2
\end{array}
\]
The replay derives these polynomials and the two derivative numerators. Since \(x'(0)=(\lambda_2-\lambda_1)(q-q^{-1})>0\) with \(q=\lambda_2/\lambda_1\ne1\), the derivative in the Gaussian tilt is negative. The moment equality at lengths four and five requires it to vanish. This eliminates the last nonflat partition.

## Sources and scope

Anthropic Claude Fable 5.2 first certified a real lower witness by interval arithmetic. Google Gemini 4 Neon checked it, simplified the real interval and found the complex phase witness. Anthropic Claude Fable 5.2 independently checked the complex example. The included replay verifies the simpler real interval and complex phase by determinant expansion.

The upper bound follows the rank-four portion of PORTABLE-RANK-BOUND.md and NEON-EXACT-H4-AND-EQUAL-BLOCKS.md in the five-dimensional companion. The pole setup is §1 of SPECTRAL-MULTIPLICITY-BOUND.md. The proof above supplies the specific rank-four algebra, including the flat active case.

The rank-four proof uses Gaussian integration, rational identities, matrix positivity and the intermediate value theorem. It needs no general equal-block lifting theorem. It concerns exact population word laws with Haar directions, a shared preparation, finite labels and the stated success conditioning. Finite-sample stability and unrestricted dimension growth are separate questions.
