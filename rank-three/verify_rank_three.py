"""Exact arithmetic checks for the rank-three appendix. Python standard library only."""

from fractions import Fraction
from itertools import product
from math import factorial, prod


def gamma_moment(power, alpha):
    """Moment of a shape 1/alpha, scale alpha gamma variable."""
    return prod(1 + alpha * index for index in range(power))


def moment(levels, alpha, degree, offsets):
    """Integrate S**degree times the indicated product of coordinate weights."""
    terms = []
    for powers in product(range(degree + 1), repeat=len(levels)):
        if sum(powers) != degree:
            continue
        coefficient = factorial(degree) // prod(map(factorial, powers))
        terms.append(coefficient * prod(
            level ** power * gamma_moment(power + offset, alpha)
            for level, power, offset in zip(levels, powers, offsets, strict=True)
        ))
    return sum(terms)


def check_identities(alpha):
    # The rank-two cubic identity is polynomial of degree at most three in
    # each variable. Four distinct interpolation nodes per axis suffice.
    for left, right in product(range(1, 5), repeat=2):
        levels = (left, right)
        p1 = sum(levels)
        z2 = moment(levels, alpha, 2, (0, 0))
        z3 = moment(levels, alpha, 3, (0, 0))
        assert z3 - (1 + alpha) * p1 * z2 == (
            alpha * (1 + alpha) * p1 * (left - right) ** 2
        )

    # The rank-three identity has degree at most four in each variable.
    # Check unsorted triples as well so this is a full tensor interpolation grid.
    for levels in product(range(1, 6), repeat=3):
        p1 = sum(levels)
        p2 = sum(level ** 2 for level in levels)
        leading = (1 + alpha) * p1
        constant = leading ** 2 - alpha * (1 + alpha) * p2

        for omitted in range(3):
            offsets = tuple(int(index != omitted) for index in range(3))
            mean = moment(levels, alpha, 1, offsets)
            second = moment(levels, alpha, 2, offsets)
            assert mean == leading - alpha * levels[omitted]
            assert second == 2 * leading * mean - constant

        mean = Fraction(p1, 3)
        r = mean - levels[2]
        d = levels[0] - levels[1]
        positive_form = (
            Fraction(9, 2) * r ** 2 * levels[2] ** 2
            + d ** 2 * (Fraction(3, 2) * mean ** 2 + 9 * mean * r
                        + 3 * r ** 2 + d ** 2 / Fraction(2))
        )
        z2, z3, z4 = (moment(levels, alpha, degree, (0, 0, 0)) for degree in (2, 3, 4))
        assert z4 - 2 * leading * z3 + constant * z2 == (
            alpha ** 2 * (alpha + 1) * positive_form
        )


def check_witness(alpha, d12_squared, first, fourth, complement):
    levels = (Fraction(1), Fraction(2, 3), Fraction(1, 3))
    d13_squared = Fraction(1, 36)
    assert 3 - 9 * d12_squared / 2 - 9 * d13_squared == complement > 0
    values = []
    for n in (2, 3, 4):
        b_n = 2 * alpha * (
            d12_squared / 4 * moment(levels, alpha, n - 2, (1, 1, 0))
            + d13_squared / 4 * moment(levels, alpha, n - 2, (1, 0, 1))
        )
        z_n = moment(levels, alpha, n, (0, 0, 0))
        values.append(Fraction(1, 4) - b_n / z_n)
    assert values == [first, first, fourth]
    return values, fourth - first


def main():
    if not __debug__:
        raise RuntimeError("Run this checker with assertions enabled.")
    cases = (
        ("real", 2, Fraction(7, 36), Fraction(7, 32), Fraction(779, 3552), Fraction(15, 8)),
        ("complex", 1, Fraction(1, 9), Fraction(19, 80), Fraction(3433, 14448), Fraction(9, 4)),
    )
    for field, alpha, d12_squared, first, fourth, complement in cases:
        check_identities(alpha)
        probabilities, gap = check_witness(alpha, d12_squared, first, fourth, complement)
        print(f"{field}: exact rank-two and rank-three polynomial identities passed")
        print(f"{field}: Schur complement {complement}; pair probabilities "
              f"{', '.join(map(str, probabilities))}; length-four gap {gap}")


if __name__ == "__main__":
    main()
