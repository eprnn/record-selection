# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""Certify the fourth-moment slope of every mixed-five adjacent tree."""

from itertools import combinations

import sympy as sp


def tree_terms(q, beta, lower_branch):
    a, b, c, u = q**2, (1 - q) / 2, (1 + q) / 2, q**2 + sp.Rational(1, 2)
    sites = [a, b, u, c] if lower_branch else [b, a, c, u]
    ranks = [1 + (x == u) for x in sites]
    ratio = 2 * (1 - q**2) / (1 + 2 * q**2)
    pole = [-(1 + beta) * (ratio**2 if x == u else 1) for x in sites]
    divergence = [
        sp.factor(sum((beta * ranks[i] * ranks[j] * x * y - pole[i] * x**2) /
                      (x - y) for j, y in enumerate(sites) if j != i))
        for i, x in enumerate(sites)
    ]
    # Each entry here is the squared edge times its two success eigenvalues.
    edges = {
        (i, i + 1): sp.factor(-sum(divergence[:i + 1]) * (sites[i + 1] - sites[i]))
        for i in range(3)
    }
    double_index = sites.index(u)
    block_norm = 2 + 4 * beta + pole[double_index]
    edges[double_index, 4] = sp.factor(u**2 * block_norm / 2)
    return [*sites, u], edges


def quartic_slope(q, beta, lower_branch):
    sites, edges = tree_terms(q, beta, lower_branch)
    edge_sum = sp.factor(sum(edges.values()))
    edge_prime = sp.factor(sum(weight * (sites[i] + sites[j])
                               for (i, j), weight in edges.items()))
    disjoint = [(first + second, x * y) for (first, x), (second, y)
                in combinations(edges.items(), 2) if set(first).isdisjoint(second)]
    pair_sum = sp.factor(sum(weight for _, weight in disjoint))
    pair_prime = sp.factor(sum(weight * sum(sites[i] for i in nodes)
                               for nodes, weight in disjoint))
    numerator = sp.factor(beta * (beta + 1) * edge_sum**2 / 2 - beta * pair_sum)
    numerator_prime = sp.factor(beta * (beta + 1) * edge_sum * edge_prime - beta * pair_prime)

    # [v^j] prod_i (1-v*x_i)^(-beta), via its logarithmic derivative.
    moment = [sp.Integer(1)]
    for j in range(1, 6):
        moment.append(sp.factor(beta * sum(moment[j - k] * sum(x**k for x in sites)
                                           for k in range(1, j + 1)) / j))
    den_prime = 5 * moment[5] - beta * sum(sites) * moment[4]
    return sp.factor(numerator_prime * moment[4] - numerator * den_prime)


def certify(beta, lower_branch):
    q = sp.Symbol("q")
    left, right = (0, sp.Rational(1, 2)) if lower_branch else (sp.Rational(1, 2), 1)
    num, den = quartic_slope(q, beta, lower_branch).as_numer_denom()
    # Remove only positive factors on the open branch, then map y>0 onto it.
    expected_den = (2 * q + 1)**2 * ((q - 1)**2 if lower_branch else 1)
    scale = sp.cancel(den / expected_den)
    assert scale.is_Rational and scale > 0
    reduced = sp.Poly(num, q)
    if lower_branch:
        reduced = reduced.exquo(sp.Poly(q**2, q))
    assert reduced.degree() == 22
    transformed = reduced.transform(sp.Poly(left + right * q, q), sp.Poly(1 + q, q))
    coefficients = transformed.all_coeffs()
    assert len(coefficients) == 23 and all(value < 0 for value in coefficients)
    print(f"beta={beta}, q in ({left}, {right}): all 23 coefficients negative; "
          f"highest {coefficients[0]}, constant {coefficients[-1]}")


if __name__ == "__main__":
    for beta in (sp.Rational(1, 2), sp.Integer(1)):
        for lower_branch in (True, False):
            certify(beta, lower_branch)
