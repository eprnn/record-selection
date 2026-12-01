# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""Exact projection and lifting for the regular five-simple-eigenvalue branch.

Run with: uv run --script phase3/five_regular_cad.py
All root isolation, comparisons, and root counts use rational arithmetic.
"""

from collections import Counter
from math import comb

import sympy as sp


x, b, c, d, e = sp.symbols("x b c d e")
B_MAX = sp.Rational(2, 5)


def quintic_data():
    """Normalize trace to one; compute power sums and the two pair equations."""
    elementary = [1, 1, b, c, d, e]
    powers = [5]
    for n in range(1, 8):
        value = sum((-1)**(j-1) * elementary[j] * powers[n-j]
                    for j in range(1, min(n, 6)))
        if n <= 5:
            value += (-1)**(n-1) * n * elementary[n]
        powers.append(sp.expand(value))

    quintic = x**5 - x**4 + b*x**3 - c*x**2 + d*x - e
    slopes = sp.Poly(sp.diff(quintic, x), x).all_coeffs()
    pair = [sp.expand(sum(v * powers[n+4-j] for j, v in enumerate(slopes)))
            for n in (2, 3)]
    matrix, rhs = sp.linear_eq_to_matrix(pair, (d, e))
    pencil = 320*b**2 - 76*b - 240*c - 1
    assert sp.cancel(matrix.det() / pencil).is_Rational
    assert matrix.det() != 0
    de = dict(zip((d, e), [sp.cancel(v) for v in matrix.inv() * rhs]))
    for v in de.values():
        scale = sp.cancel(sp.denom(v) / pencil)
        assert scale.is_Rational and scale != 0
    return quintic, powers, de, pencil


def product_jet(left, right):
    return [sp.expand(sum(left[i] * right[k-i] for i in range(k+1)))
            for k in range(4)]


def obstruction(powers, de, pencil, beta):
    """N_j are coefficients of det(I-vW_t)^(-beta), expanded to t^3."""
    moments = [[1, 0, 0, 0]]
    for k in range(1, 5):
        terms = []
        for j in range(1, k+1):
            trace = [comb(j+h-1, h) * powers[j+h] for h in range(4)]
            terms.append(product_jet(trace, moments[k-j]))
        moments.append([sp.expand(beta * sum(col) / k) for col in zip(*terms)])

    G = [1, -1, b, -c]
    U = product_jet(G, product_jet(moments[2], moments[2]))
    V = product_jet(G, moments[4])
    determinant = sp.expand(U[2] * V[3] - U[3] * V[2])
    numerator, denominator = sp.fraction(sp.factor(determinant.subs(de, simultaneous=True)))
    scale = sp.cancel(denominator / pencil**2)
    assert scale.is_Rational and scale != 0
    terms = sp.factor_list(numerator)[1]
    assert len(terms) == 1 and terms[0][1] == 1
    Z = terms[0][0]
    assert sp.degree(Z, c) == 6 and sp.Poly(Z, c).LC().is_nonzero
    assert sp.Poly(Z, c).LC().is_Rational  # no vertical component or roots at infinity
    return Z


def factors(expr):
    return [factor for factor, _ in sp.factor_list(expr)[1]]


def fiber(B, Z, boundaries, quintic):
    """Isolate every real Z(B,c)=0 jointly with all excluded boundary zeros."""
    walls = [factor.subs(b, B) for factor in boundaries]
    if any(factor == 0 for factor in walls):
        return Counter()  # the entire fiber violates a necessary open condition
    polys = [sp.Poly(poly, c) for poly in [Z.subs(b, B), *walls]]
    data = sp.intervals(polys, eps=sp.Rational(1, 10**12), strict=True)
    counts = Counter()
    for (lo, hi), memberships in data:
        if 0 not in memberships:
            continue
        if len(memberships) > 1:
            counts["boundary"] += 1
            continue
        # The number of positive roots cannot change within this isolating
        # interval: the determinant root is separated from disc(F), F(0), and
        # the pencil pole. A rational representative thus suffices.
        C = (lo + hi) / 2
        f = sp.Poly(quintic.subs({b: B, c: C}), x)
        assert f.degree() == 5 and f.discriminant() != 0 and f.eval(0) != 0
        n = int(f.count_roots(0, sp.oo))
        assert n < 5, (B, lo, hi)
        counts[n] += 1
    return counts


def audit(beta, powers, de, pencil, quintic, boundaries):
    Z = obstruction(powers, de, pencil, beta)
    z_discriminant = sp.discriminant(Z, c)
    projections = [z_discriminant] + [sp.resultant(Z, h, c) for h in boundaries]
    assert all(projections)
    walls = sorted({f for expr in projections for f in factors(expr)}, key=str)
    intervals = sp.intervals([sp.Poly(f, b) for f in walls],
                             eps=sp.Rational(1, 10**12), strict=True,
                             inf=0, sup=B_MAX)
    cuts = [(lo, hi) for (lo, hi), _ in intervals if hi > 0 and lo < B_MAX]

    counts = Counter()
    endpoints = [sp.S.Zero]
    for lo, hi in cuts:
        endpoints.extend((lo, hi))
    endpoints.append(B_MAX)
    for lo, hi in zip(endpoints[::2], endpoints[1::2]):
        assert lo < hi
        counts.update(fiber((lo+hi)/2, Z, boundaries, quintic))
    assert "boundary" not in counts

    # A physical quintic (five distinct positive roots) is an OPEN condition
    # on the regular (b,c)-plane. A nonsingular real Z=0 point extends on a
    # real arc. An arc cannot stay on a b-fiber since LC_c(Z) is a nonzero
    # constant. It would therefore meet an already-checked open b-sector.
    # A singular point must annihilate both projected partial derivatives.
    singular = sp.gcd(sp.resultant(Z, sp.diff(Z, c), c),
                      sp.resultant(Z, sp.diff(Z, b), c))
    singular_factors = [sp.Poly(h, b) for h in factors(singular)]
    assert all(f.degree() == 1 for f in singular_factors)
    singular_B = sorted(-f.TC()/f.LC() for f in singular_factors)
    assert singular_B == sorted(map(sp.Rational,
        ["1/4", "1/3", "29/80", "3/8", "23/60", "2/5"]))
    singular_counts = Counter()
    for B in singular_B:
        if 0 < B < B_MAX:  # five distinct positive roots require 0 < e2 < 2/5
            singular_counts.update(fiber(B, Z, boundaries, quintic))

    print(f"beta={beta}: {len(cuts)+1} open b-sectors, "
          f"{sum(counts.values())} real determinant sections")
    print("  positive roots of F -> sections:", sorted(counts.items()))
    print("  exceptional fibers:", sorted(singular_counts.items(), key=str))


def main():
    F, powers, de, pencil = quintic_data()
    quintic = sp.factor(F.subs(de, simultaneous=True))
    cleared = sp.cancel(quintic * pencil)
    boundary_discriminant = sp.discriminant(cleared, x)
    boundaries = sorted(set([pencil, *factors(boundary_discriminant),
                             *factors(sp.numer(de[e]))]), key=str)
    assert all(sp.degree(h, c) > 0 for h in boundaries)
    for beta in (sp.S.Half, sp.S.One):
        audit(beta, powers, de, pencil, quintic, boundaries)


if __name__ == "__main__":
    main()
