# Rank-four dependency of the H5 upper bound

The H5 argument uses $H_\mathbb{F}(4)\le6$ in both fields. It needs neither sharpness at four nor the general-dimensional bounds mentioned in the older rank-four note.

Restrict to the support of the total effect $M$. Each effect vanishes on $\ker M$ by positivity and $A_g\preceq M$. Haar direction on the support is independent of the squared projection onto it. Its squared projection contributes the same $n$th moment to the numerator and denominator of each success-conditioned word law, so restriction or silent padding preserves the laws.

For every active rank at most three, a nonflat spectrum has a singleton and at most three distinct levels. The singleton pole rule in [Section 1 of the spectral proof](SPECTRAL-MULTIPLICITY-BOUND.md#1-a-finite-prefix-determines-moments-under-every-gaussian-tilt) gives scalarity after at most six successes. On a flat active spectrum, the mark shares depend only on the active direction and the total survival weight depends only on the squared projection, giving consistency. This supplies the lower-rank part without a separate proof of the sharp rank-three horizon.

At active rank four the flat case is the same. The partitions $1+3$ and $1+1+2$ use the singleton pole rule, with ceilings four and six. For $1+1+1+1$ use the secant argument in Appendix B of the [main paper](../../../record-selection.pdf), also explained in the [rank-four proof companion](../../../rank-four/PROOF.md#upper-bound-algebra). Order the four distinct positive levels as $\lambda_1<\lambda_2<\lambda_3<\lambda_4$, and write $F(x)=\prod_i(x-\lambda_i)$ and $y_i=\lambda_i^2F'(\lambda_i)^2$. The first tilted identity makes the centered mark zero on the diagonal. The cleared second tilted difference has form $t^5(a+bt)$, so the pole evaluations give
\[
a\lambda_i+b=-c_2\beta(\beta+1)y_i,
\]
where $c_2$ is the constant in the centered second-mark identity. Cancelling the common squared difference $(\lambda_4-\lambda_3)^2$ gives
\[
\frac{y_4}{y_3}
=\left(\frac{\lambda_4}{\lambda_3}\right)^2
 \left(\frac{\lambda_4-\lambda_1}{\lambda_3-\lambda_1}\right)^2
 \left(\frac{\lambda_4-\lambda_2}{\lambda_3-\lambda_2}\right)^2
>\frac{\lambda_4-\lambda_2}{\lambda_3-\lambda_2}.
\]
Since $y_2>0$, the point $(\lambda_3,y_3)$ lies strictly below the chord through $(\lambda_2,y_2)$ and $(\lambda_4,y_4)$. Hence the pole values can be affine in $\lambda_i$ only if $c_2=0$. The centered quadratic mark has zero second moment and vanishes because the Gaussian has full support.

Appendix B and Section 2 of the [earlier rank-four proof](NEON-EXACT-H4-AND-EQUAL-BLOCKS.md) treat $2+2$ over both fields by the strictly signed quartic Wronskians. The companion includes exact-arithmetic and numerical checks for that calculation.

The earlier note may still refer to the historical lower witnesses for $H(4)\ge6$, to sharper rank-three results and to general-dimensional lifting arguments. They are outside this export. The complete ranked hypothesis needed by H5 is covered above. The proof of the H5 lower bound is separate, included and fully replayable.
