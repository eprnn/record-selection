#!/usr/bin/env python3
"""Verify the rank-four certificates with exact rational arithmetic.

The lower calculation uses the bivariate Gaussian determinant formula.
The upper calculation rederives the two 2+2 Wronskian polynomials.
No archived output, package download or floating-point calculation is used.
"""

from fractions import Fraction as Q
from math import factorial, prod

LEVELS = (14, 10, 13, 5)
EDGES = ((0, 2), (0, 3), (1, 2), (1, 3))


def multiply(left, right):
    terms = [Q(0)] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            terms[i + j] += a * b
    return terms


def product(polynomials):
    result = [Q(1)]
    for polynomial in polynomials:
        result = multiply(result, polynomial)
    return result


def power_series(polynomial, exponent, order=6):
    """Coefficients of a unit-constant polynomial to a rational power."""
    assert polynomial[0] == 1
    coefficients = [Q(1)]
    for n in range(1, order + 1):
        coefficients.append(sum(
            ((exponent + 1) * j - n) * polynomial[j] * coefficients[n - j]
            for j in range(1, min(n, len(polynomial) - 1) + 1)
        ) / n)
    return coefficients


def gaussian_ratios(beta, squared_edges, cycle):
    """E[X^k W^(n-k)]/E[W^n] for k=2,4, with scale-one Gaussian squares."""
    factors = [[Q(1), Q(-x)] for x in LEVELS]
    d = product(factors)
    e = [Q(0)] * 3
    for (i, j), weight in zip(EDGES, squared_edges, strict=True):
        complement = product(factors[m] for m in range(4) if m not in (i, j))
        for degree, value in enumerate(complement):
            e[degree] -= weight * value
    u, v, w, x = squared_edges
    determinant = u * x + v * w - 2 * cycle
    total = power_series(d, -beta)
    scale1 = power_series(d, -beta - 1)
    scale2 = power_series(d, -beta - 2)
    second = [-beta * value for value in multiply(e, scale1)]
    quartic_square = multiply(multiply(e, e), scale2)
    fourth = [
        beta * (beta + 1) / 2 * a - beta * determinant * b
        for a, b in zip(quartic_square, scale1)
    ]

    def ratio(terms, n, k):
        return terms[n - k] * factorial(k) * factorial(n - k) / (total[n] * factorial(n))

    return (
        tuple(ratio(second, n, 2) for n in range(2, 7)),
        tuple(ratio(fourth, n, 4) for n in (4, 5)),
    )


def fourth_gap(beta, squared_edges, cycle):
    _, (four, five) = gaussian_ratios(beta, squared_edges, cycle)
    return five - four


def positive_effects(squared_edges):
    """A±=(M0±D/100)/28, with eigenvalue min(M0)=5."""
    assert min(squared_edges) > 0
    assert 2 * sum(squared_edges) < (100 * min(LEVELS)) ** 2
    assert max(LEVELS) == 14


def check_complex():
    beta = Q(1)
    u = tuple(map(Q, (23037, 5187, 11556, 5300)))
    a = fourth_gap(beta, u, Q(0))
    b = fourth_gap(beta, u, Q(1)) - a
    assert b != 0
    cycle = -a / b
    assert cycle < 0 and cycle * cycle < prod(u)
    phase_square = cycle * cycle / prod(u)
    assert phase_square == Q(80955217763368156516, 110016320849827935075)
    pair, (r4_4, r5_4) = gaussian_ratios(beta, u, cycle)
    assert r4_4 == r5_4
    assert pair[:4] == (Q(40),) * 4
    assert pair[4] - pair[3] == Q(-162816, 148725067)
    positive_effects(u)
    print("Complex witness")
    print("phase cosine squared:", phase_square)
    print("signed cycle:", cycle)
    print("pair ratios through length six:", *(str(value) for value in pair))


def real_edges(t):
    return (
        Q(14494 + t, 5),
        Q(8714 - 9 * t, 5),
        Q(4232 + 3 * t, 5),
        Q(t),
    )


def opposite_real_phase_gap_sign(u):
    beta = Q(1, 2)
    base = fourth_gap(beta, u, Q(0))
    cycle_coefficient = fourth_gap(beta, u, Q(1)) - base
    assert base < 0 and cycle_coefficient < 0
    # The required phase has cycle=-sqrt(prod(u)). Compare positive squares.
    difference = base**2 - cycle_coefficient**2 * prod(u)
    sign = (difference < 0) - (difference > 0)
    return sign, difference


def check_real():
    beta = Q(1, 2)
    endpoint_edges = [real_edges(t) for t in (400, 500)]
    for u in endpoint_edges:
        positive_effects(u)
    # Positivity of every u and the Frobenius estimate hold throughout by affinity.
    pairs = [gaussian_ratios(beta, u, Q(0))[0] for u in endpoint_edges]
    assert pairs[0] == pairs[1]
    pair = pairs[0]
    assert pair[:4] == (Q(8),) * 4
    assert pair[-1] - pair[-2] == Q(-61056, 71560805)
    # The pair ratios are affine in t. Thus the endpoints certify them at the IVT root.
    signs = [opposite_real_phase_gap_sign(u) for u in endpoint_edges]
    assert [sign for sign, _ in signs] == [-1, 1]
    print("Real witness")
    print("pair ratios through length six:", *(str(value) for value in pair))
    print("pair gap at 6->5:", pair[-1] - pair[-2])
    for t, (sign, difference) in zip((400, 500), signs, strict=True):
        print(f"t = {t}, fourth gap sign = {sign:+d}, squared difference = {difference}")


def derivative(poly):
    return [i * coeff for i, coeff in enumerate(poly)][1:]


def wronskian(numerator, denominator):
    return [a - b for a, b in zip(
        multiply(derivative(numerator), denominator),
        multiply(numerator, derivative(denominator)),
        strict=True,
    )]


def reduce_symmetric_quartic(raw):
    """Divide by u^2 and express in x = u+1/u-2."""
    a, b, c, d, e = raw
    assert a == e and b == d
    return [2*a + 2*b + c, 4*a + b, a]


def upper_ratio(beta, delta):
    norm = Q(4)*beta/(2*beta + 1)
    trace2 = [Q(2), 2*norm, Q(2)]
    trace4 = [Q(2), 4*norm, norm**2 - 4*norm + delta, 4*norm, Q(2)]
    numerator = [beta**2/8*a + beta/4*b
                 for a,b in zip(multiply(trace2, trace2), trace4, strict=True)]

    def binomial_coefficient(k):
        return prod((2*beta + j for j in range(k)), start=Q(1))/factorial(k)

    denominator = [binomial_coefficient(k)*binomial_coefficient(4-k)
                   for k in range(5)]
    return reduce_symmetric_quartic(numerator), reduce_symmetric_quartic(denominator)


def check_upper():
    # The variable here is x = u+1/u-2. The correction delta enters the
    # numerator affinely, so evaluating at 0 and 1 checks its coefficients.
    for delta in (Q(0), Q(1)):
        real_num, real_den = upper_ratio(Q(1, 2), delta)
        complex_num, complex_den = upper_ratio(Q(1), delta)
        assert real_num == [Q(9, 4) + delta/8, Q(9, 4), Q(3, 8)]
        assert real_den == [Q(5), Q(5), Q(1)]
        assert complex_num == [Q(25, 3) + delta/4, Q(20, 3), Q(1)]
        assert complex_den == [Q(35), Q(28), Q(5)]
        assert wronskian(real_num, real_den) == [-Q(5, 8)*delta, -Q(3, 4)-delta/4, -Q(3, 8), 0]
        assert wronskian(complex_num, complex_den) == [-7*delta, -Q(40, 3)-Q(5, 2)*delta, -Q(16, 3), 0]
    print("Both fourth-moment ratios and upper-bound Wronskians verified as affine polynomial identities in delta.")

if __name__ == "__main__":
    check_complex()
    check_real()
    check_upper()
