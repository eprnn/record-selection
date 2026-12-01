"""Exact spherical moments for Fable's overlapping-record horizon example."""
from fractions import Fraction
from math import comb, prod


def multiply(left, right):
    result = {}
    for a, coefficient in left.items():
        for b, factor in right.items():
            key = tuple(x + y for x, y in zip(a, b))
            result[key] = result.get(key, 0) + coefficient * factor
    return result


ONE = {(0, 0, 0, 0): 1}
M = {(2, 0, 0, 0): 1, (0, 2, 0, 0): 1, (0, 0, 2, 0): 2, (0, 0, 0, 2): 2}
N = {
    (2, 0, 0, 0): 1, (0, 2, 0, 0): -1, (0, 0, 2, 0): 2, (0, 0, 0, 2): -2,
    (1, 0, 1, 0): 2, (0, 1, 0, 1): 2,
}
A = {key: Fraction(value, 2) for key, value in M.items()}
for key, value in N.items():
    A[key] = A.get(key, 0) + Fraction(3, 25) * value


def power(poly, exponent):
    result = ONE
    for _ in range(exponent):
        result = multiply(result, poly)
    return result


def sphere_monomial(exponents):
    """A spherical monomial via Gaussian Wick moments and radial moments."""
    if any(exponent % 2 for exponent in exponents):
        return Fraction(0)
    numerator = prod(prod(range(1, exponent, 2)) for exponent in exponents)
    denominator = prod(range(len(exponents), len(exponents) + sum(exponents), 2))
    return Fraction(numerator, denominator)


def sphere_average(poly):
    return sum(coefficient * sphere_monomial(key) for key, coefficient in poly.items())


def prefix_moment(horizon, prefix):
    # The common 1/2.5 scale on both class and total weights cancels.
    return sphere_average(multiply(power(A, prefix), power(M, horizon - prefix))) / (
        sphere_average(power(M, horizon))
    )


def block_fourth_coefficients():
    """Coefficients of E[N^4 | t] in the basis t^j (1-t)^(4-j)."""
    coefficients = [Fraction(0)] * 5
    for key, coefficient in power(N, 4).items():
        first, second = key[:2], key[2:]
        weight = sphere_monomial(first) * sphere_monomial(second)
        if weight:
            coefficients[sum(first) // 2] += coefficient * weight
    return coefficients


def main():
    expected = {
        1: Fraction(1, 2),
        2: Fraction(1, 4) + Fraction(3, 25)**2 / 2,
        3: Fraction(1, 8) + 3 * Fraction(3, 25)**2 / 4,
    }
    for horizon in range(1, 11):
        for prefix in range(1, min(3, horizon) + 1):
            assert prefix_moment(horizon, prefix) == expected[prefix]
    moments = [prefix_moment(h, 4) for h in (4, 5)]
    change = moments[1] - moments[0]
    assert change != 0
    # Any other length-four pattern is determined by the first four moments.
    for rare_count in range(5):
        difference = sum(
            (-1)**j * comb(4 - rare_count, j)
            * (prefix_moment(5, j + rare_count) - prefix_moment(4, j + rare_count))
            for j in range(5 - rare_count)
        )
        assert difference == (-1)**rare_count * change
    print("Prefix moments 1, 2, 3:", *(str(expected[j]) for j in range(1, 4)))
    for horizon, moment in zip((4, 5), moments):
        print(f"h={horizon}, four first-class marks: {moment} = {float(moment):.16f}")
    print(f"h5 - h4: {change} = {float(change):+.10g}")
    print("Conditional fourth moment coefficients:", *block_fourth_coefficients())


if __name__ == "__main__":
    main()
