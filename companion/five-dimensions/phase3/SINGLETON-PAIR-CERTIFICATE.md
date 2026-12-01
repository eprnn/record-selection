# Five levels where two recorded marks first change at the eighth success

**24 November follow-up.** The [completed five-dimensional proof](FIVE-QUARTIC-OBSTRUCTION.md) establishes a sharp full-record horizon of seven over both fields. The pair-only results below describe a different observable.


In the real and complex spherical selection models there is a strictly positive binary detector with five distinct success eigenvalues for which the two-mark marginal is identical at lengths 2 through 7 and changes at length 8. Yet the four-mark marginal already changes from length 4 to 5 in the same detector. An observer who records four outcomes can detect a selection effect that an observer retaining only pairs will miss even after seven successes. At the time of this construction the full-record horizon was bounded between seven and eight.

The construction follows a question from Anthropic Claude Fable 5.2 and Google Gemini 4 Neon’s all-dimension pair obstruction. A fresh independent algebra check supplied the positive five-node family below. OpenAI GPT-6.2 Astra constructed physical detector weights on it and tested the full-record implication. [Executable certificate](singleton_pair_certificate.py)

## From five success probabilities to a detector

Let the total success effect be diagonal with five distinct positive entries \(x_i<1\), in increasing order. Let \(g\) be an isotropic real or complex Gaussian with independent squared coordinates of gamma shape \(\beta=1/2\) or \(1\) and unit scale. For a real symmetric, centered matrix \(B\), set \(W=g^*Mg\) and \(X=g^*M^{1/2}BM^{1/2}g\). The Gaussian radius cancels from each selected-word probability. Under the normalized tilt by \(e^{tW}\), the individual scales are \(w_i=x_i/(1-tx_i)\). Our two mark effects are
\[
 E_\pm=M^{1/2}(I\pm B/10)M^{1/2}/2.
\]
Give \(B\) zero diagonal and positive off-diagonal entries only on the chain \(1-2-3-4-5\). Write \(e_i=B_{i,i+1}^2\). Flipping alternating coordinate signs reverses \(X\) and fixes \(W\), so every odd centered moment is zero. To keep the pair marginal identical through length seven we require the Taylor coefficients of
\[
 \mathbb E_t[X^2]/\beta = 2\sum e_i w_iw_{i+1},\qquad
 \mathbb E_t[W^2]/\beta = \sum w_i^2+\beta(\sum w_i)^2
\]
to agree through degree five. This fixes the centered second-moment ratio at one. Multiplying back by the analytic tilt normalizer gives the same zero orders for the unnormalized mixed moments. In particular this tests all ordered binary pairs, at every indicated length.

Put \(p_m=\sum x_i^m\), \(F(x)=\prod_i(x-x_i)\), and \(b_0=0\). For \(m\ge1\), the right side's coefficient of \(t^{m-1}\) is
\[
 b_m=m p_{m+1}+\beta\sum_{j=1}^m p_jp_{m+1-j}.
\]
Since \(w_iw_j=x_ix_j(w_j-w_i)/(x_j-x_i)\), expanding the left side gives \(\sum_i z_ix_i^m\). Determine the five residues \(z_i\) from \(\sum_i z_ix_i^m=b_m\) for \(m=0,\ldots,4\) by ordinary polynomial interpolation. Their sum is zero. The chain edges exist precisely when the cumulative flows \(f_i=-\sum_{j\le i}z_j\), \(i=1,\ldots,4\), are nonnegative; use \(e_i=f_i(x_{i+1}-x_i)/(2x_ix_{i+1})\). Here every flow is strictly positive.

For clarity about the two outstanding coefficients, let \(T b_m=b_{m+1}\). In \(b_m\) the equal-index terms give \((1+\beta)m\sum_i x_i^{m+1}\). Each unequal-index term is a linear combination of \(x_i^m,x_j^m\), including at \(m=0\). It follows that
\[
 F(T)b_k=(1+\beta)\sum_i x_i^{k+2}F'(x_i).
\]
The residue sequence obeys \(F(T)\sum_i z_ix_i^k=0\). The sums for \(k=0,1\) therefore force the next two coefficients to match, and a nonzero sum for \(k=2\) forces the first pair failure at eight.

## A certified positive spectrum

Set \(y=(0,10,16,17+t,19)\), \(A_j=\sum_i y_i^j\prod_{l\ne i}(y_i-y_l)\), and
\[
 h=\frac{A_1 A_2-A_0 A_3}{2(A_0 A_2-A_1^2)},\qquad x_i=(h+y_i)/24.
\]
Take a root of \(A_0 h^2+2A_1h+A_2=0\) in the rational interval
\([0.6895796339630,0.6895796339633]\). The verifier checks opposite signs at the exact endpoints and a strictly negative denominator throughout. The intermediate value theorem supplies a root. The formula for \(h\) eliminates the cubic weighted sum: at this root \(A_1 h^2+2A_2h+A_3=0\), hence the quadratic and cubic weighted sums of the translated nodes both vanish. The next weighted sum for the scaled nodes lies between 0.00046622 and 0.00046624. The proof only needs existence.

The four cumulative flows are approximately (0.577, 7.719, 19.926, 64.470) over the reals and (1.061, 13.238, 38.004, 99.446) over the complex field. Rational endpoints and Arb interval arithmetic certify every sign. The verifier also bounds \(\|B\|_{\rm op}^2\le\operatorname{tr}(B^2)=2\sum e_i<100\); both mark effects are strictly positive and their sum lies below the identity.

**The four-mark control.** For \(u_i=e_iw_iw_{i+1}\), the weighted chain has \(T_2=2\sum u_i\) and \(T_4=2\sum u_i^2+4\sum u_i u_{i+1}\), its traces of the second and fourth powers. The normalized numerator \(\mathbb E_t[X^4]/4!=\beta^2 T_2^2/8+\beta T_4/4\). The derivative of \(\mathbb E_t[X^4]/\mathbb E_t[W^4]\) at zero lies in \((-0.0460,-0.0459)\) real and \((-0.0411,-0.0410)\) complex. Thus the four-plus event changes when a fifth success is required. All lower centered moments agree, so its nonzero fourth-order term survives expansion into mark probabilities. For this detector the first full-record failure is five. At the specified contrast the four-plus probability changes by about −6.14 × 10⁻⁸ real or −4.145 × 10⁻⁸ complex. The two-plus change at eight is about −1.27 × 10⁻⁸ or −1.97 × 10⁻⁹, respectively. The verifier converts the fourth-moment derivative using the ratio of the fourth and fifth moments of the Gaussian success weight; the second-moment gap at eight comes from the first nonzero pole sum and the eighth weight moment.

An independent reviewer reconstructed the four edge squares from the raw pair equations and expanded the full tridiagonal Gaussian determinant through total degree eight at 65-digit precision. Both fields reproduced the four-plus and two-plus changes above. The interval certificate establishes their signs. Run `uv run --script phase3/singleton_pair_certificate.py`. Changing the overall scale of the success eigenvalues has no effect on selected-word probabilities. The two fields use separate chain weights.

## Which spectra could hide a change for seven successes?

For \(s\ge2\) **simple equally spaced** positive eigenvalues, \(s+1\) successes always suffice for exact full-record consistency in this model. Indeed, a nonscalar centered mark surviving that far needs \(\sum x_i^2F'(x_i)=0\) by the existing pair obstruction. Centering is legitimate because the one-mark identities through \(s\) equalize its diagonal entries. Write \(x_j=a+jg\), \(0\le j\le m=s-1\). The derivative weights are \((-1)^{m-j} g^m j!(m-j)!\). Pair nodes from the outside inward. For even \(m\), their squared-node sum is \(2(c^2+v^2)\); for odd \(m\), their difference is \(4cv\), where \(c\) is the common midpoint and \(v\) the distance to it. The absolute contributions decrease strictly as \(v\) decreases, the factorial product is nonincreasing, and an unpaired center contributes only its single term. The alternating sum starts positive and is strictly positive. The same obstruction excludes all simple spectra outside its polynomial zero set. These are upper bounds. The usual flat-success case gives consistent records even with nonscalar marks. [Interpolation weights, Berrut and Trefethen, §3](https://doi.org/10.1137/S0036144502417715)

For the **three singletons and one double level** in dimension five, let \(F\) contain the four distinct eigenvalues once each. At length seven the cleared tilted second-moment difference has degree at most six and vanishes at zero to order six. Evaluating its remaining monomial at each singleton pole as in Neon's equal-block calculation forces \(x_i^2 F'(x_i)^2\) to be equal at the three singleton nodes whenever the centered second moment is positive. If the double level is one of the two lowest, the largest and next largest levels are both singletons and \(x_4|F'(x_4)|>x_3|F'(x_3)|\). This rules out a hidden full-record change beyond seven for both placements.

If the double level is third or fourth, that necessary condition can hold. Take singleton nodes \(1-v,1,1+v\). For the highest double node use \(u=2, v=1/\sqrt 2\). For the third-position double node use \(u=1+v^2, v=(\sqrt{17}-1)/4\). At the singleton nodes, canceling the common spacing factors reduces equality to \((1-v)|1-v-u|=(1+v)|1+v-u|=|1-u|/2\), which both choices satisfy. A common rescaling makes all nodes physical. These are pole tests only. The repeated block and the higher mark moments are further constraints.

The earlier four-dimensional result \(H_{\mathbb R}(4)=H_{\mathbb C}(4)=6\) passed a separate algebra review of the two Wronskians, partition cases and both lower witnesses. Its scalarity conclusion assumes a nonflat active success effect. A scalar success effect already gives agreement at all lengths with arbitrary marks. At the time of the four-dimensional audit the five-dimensional worst case was open. An ordinary source that draws a latent direction and retains trials under the same success rule reproduces these records. No observation of a cosmological boundary enters this calculation.
