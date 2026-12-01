"""Exact five-level pair realizations and full selected-record checks."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod


def design(q, beta):
    """Construct squared edges of a real symmetric detector, or rule it out."""
    one = Q(1)
    single = [q**2, (one - q) / 2, (one + q) / 2]
    double = q**2 + Q(1, 2)
    sites = sorted([*single, double])
    rank = {x: 1 + (x == double) for x in sites}
    derivative = {x: prod(x - y for y in sites if y != x) for x in sites}
    poles = {x: (x * derivative[x])**2 for x in sites}
    assert len({poles[x] for x in single}) == 1
    gamma = -(one + beta) * poles[single[0]]
    second = {x: gamma / poles[x] for x in sites}
    diagonal = 2 + 4 * beta + second[double]
    ratio = 2 * (1 - q**2) / (1 + 2 * q**2)
    assert diagonal == 2 + 4 * beta - (1 + beta) * ratio**2
    if diagonal < 0:
        return diagonal, None

    divergence = {
        x: sum((beta * rank[x] * rank[y] * x * y - second[x] * x**2) /
               (x - y) for y in sites if y != x)
        for x in sites
    }
    assert sum(divergence.values()) == 0
    edges = {}
    flow = Q(0)
    for i, (x, y) in enumerate(zip(sites, sites[1:])):
        flow -= divergence[x]
        assert flow > 0
        edges[i, i + 1] = flow * (y - x) / (x * y)
    edges[sites.index(double), 4] = diagonal / 2
    return diagonal, ([*sites, double], edges)


def determinant(sites, edges):
    """Coefficients (power of W variable, power of X variable) by matchings."""
    polynomial = {}
    for size in range(3):
        for matching in combinations(edges, size):
            used = [i for edge in matching for i in edge]
            if len(set(used)) < 2 * size:
                continue
            weight = prod(-edges[i, j] * sites[i] * sites[j] for i, j in matching)
            free = [x for i, x in enumerate(sites) if i not in used]
            for power in range(len(free) + 1):
                key = (power, 2 * size)
                value = sum(prod(-x for x in subset) for subset in combinations(free, power))
                polynomial[key] = polynomial.get(key, 0) + weight * value
    assert polynomial[0, 0] == 1
    return polynomial


def moments(sites, edges, beta, horizon=8):
    """Expand det(I-tM-uD)^(-beta) by its Euler derivative."""
    polynomial = determinant(sites, edges)
    generating = {(0, 0): Q(1)}
    ratios = {}
    for total in range(1, horizon + 1):
        for k in range(total + 1):
            j = total - k
            contributions = (
                (total + (beta - 1) * (a + b)) * coefficient *
                generating[j - a, k - b]
                for (a, b), coefficient in polynomial.items()
                if 0 < a + b and a <= j and b <= k
            )
            generating[j, k] = -sum(contributions, Q(0)) / total
            ratios[total, k] = generating[j, k] / (comb(total, k) * generating[total, 0])
    return ratios


def run(q, beta):
    diagonal, tree = design(q, beta)
    if tree is None:
        print(f"q={q}, beta={beta}: impossible, block norm squared {diagonal}")
        return
    sites, edges = tree
    contrast = Q(1, 16)
    assert max(sites) / 2 < 1 and contrast**2 * 2 * sum(edges.values()) < 1
    ratio = moments(sites, edges, beta)
    assert all(ratio[h, k] == 0 for h in range(1, 9) for k in range(1, h + 1, 2))
    assert all(ratio[h, 2] == 1 for h in range(2, 8))
    pair_gap = contrast**2 * (ratio[8, 2] - ratio[7, 2]) / 4
    four_gap = contrast**4 * (ratio[5, 4] - ratio[4, 4]) / 16
    assert pair_gap != 0 and four_gap != 0
    print(f"q={q}, beta={beta}: block norm squared {diagonal}; "
          f"four-plus gap 4 to 5 = {four_gap}; pair-plus gap 7 to 8 = {pair_gap}")


if __name__ == "__main__":
    for q in [Q(1, 4), Q(1, 3), Q(2, 3)]:
        for beta in [Q(1, 2), Q(1)]:
            run(q, beta)
