"""Exact successful word laws for orthogonal real quadratic effects."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, prod


@cache
def quadratic_moment(spectrum, order):
    """Gaussian quadratic moment, with each normal coordinate of variance one."""
    if not spectrum:
        return int(order == 0)
    eigenvalue, *remaining = spectrum
    return sum(
        comb(order, num)
        * eigenvalue**num
        * prod(range(1, 2 * num, 2))
        * quadratic_moment(tuple(remaining), order - num)
        for num in range(order + 1)
    )


def word_probability(spectra, word, horizon):
    """Probability of a prefix of a horizon-length retained book."""
    total = sum(spectra, ())
    denominator = quadratic_moment(total, horizon)
    numerator = 0
    for suffix in product(range(len(spectra)), repeat=horizon - len(word)):
        counts = Counter(word + suffix)
        numerator += prod(
            quadratic_moment(spectrum, counts[label])
            for label, spectrum in enumerate(spectra)
        )
    return Fraction(numerator) / denominator


def agrees(spectra, horizon):
    return all(
        word_probability(spectra, word, horizon)
        == word_probability(spectra, word, horizon - 1)
        for word in product(range(len(spectra)), repeat=horizon - 1)
    )


def check_identical(spectrum):
    spectra = (spectrum, spectrum)
    assert all(
        word_probability(spectra, (0,), n) == Fraction(1, 2)
        for n in range(1, 5)
    )
    distinct = [
        2 * word_probability(spectra, (0, 1), n) for n in range(2, 5)
    ]
    t1, t2, t3 = (sum(lam**k for lam in spectrum) for k in range(1, 4))
    m2, m3 = (quadratic_moment(spectrum, k) for k in (2, 3))
    expected_gap = (
        8 * t1 * (t1 * t3 - t2**2) / ((m2 + t1**2) * (m3 + 3 * t1 * m2))
    )
    assert distinct[0] - distinct[1] == expected_gap > 0
    assert distinct[1] > distinct[2]
    assert agrees(spectra, 2) and not agrees(spectra, 3)
    assert not agrees(spectra, 4)
    print("Identical nonscalar classes, distinct labels at horizons 2, 3, 4:")
    print(", ".join(map(str, distinct)))


if __name__ == "__main__":
    half = Fraction(1, 2)
    check_identical((Fraction(1), half, Fraction(0)))
    control = ((half,), (half, half, Fraction(0)))
    assert all(agrees(control, n) for n in range(2, 6))
    assert word_probability(control, (0,), 5) == Fraction(1, 3)
    print("Unequal ranks with a common positive eigenvalue and zero mode pass through 5.")
    spectra = [(Fraction(1),), (half,), (half, half), (Fraction(1), half)]
    for pair in product(spectra, repeat=2):
        common = len({value for spectrum in pair for value in spectrum if value}) == 1
        assert (agrees(pair, 2) and agrees(pair, 3)) == common
    print("Third-horizon criterion passed all 16 exact binary spectrum pairs.")
