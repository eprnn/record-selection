#!/usr/bin/env python3
"""Exact finite-horizon checks for disjoint real quadratic forms."""

from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod


def moments(spectrum, horizon):
    """Raw moments from the cumulants of a weighted sum of chi-squares."""
    cumulants = [0] + [
        2**(order - 1) * factorial(order - 1) * sum(value**order for value in spectrum)
        for order in range(1, horizon + 1)
    ]
    raw = [1]
    for order in range(1, horizon + 1):
        raw.append(sum(comb(order - 1, index - 1) * cumulants[index] * raw[order - index]
                       for index in range(1, order + 1)))
    return raw


def notebook(spectra, length):
    total = moments(tuple(value for spectrum in spectra for value in spectrum), length)[length]
    label_moments = [moments(spectrum, length) for spectrum in spectra]
    return {
        word: Fraction(prod(raw[word.count(label)] for label, raw in enumerate(label_moments)), total)
        for word in product(range(len(spectra)), repeat=length)
    }


def drop_last(law, labels):
    return {word[:-1]: sum(law[word[:-1] + (label,)] for label in range(labels))
            for word in law}


def check_case(spectra):
    labels = len(spectra)
    first, second, third = (notebook(spectra, n) for n in (1, 2, 3))
    first_agrees = first == drop_last(second, labels)
    marginal_third = drop_last(third, labels)
    second_agrees = second == marginal_third
    common = len({value for spectrum in spectra for value in spectrum if value}) == 1
    assert second_agrees == common
    assert (first_agrees and second[(0, 1)] == marginal_third[(0, 1)]) == common
    if first_agrees:
        means = [sum(spectrum) for spectrum in spectra]
        combined = [value for spectrum in spectra for value in spectrum]
        mu = sum(means)
        ratio = sum(value**2 for value in combined) / mu
        variance_numerator = sum(value * (value - ratio)**2 for value in combined)
        raw = moments(combined, 3)
        exact_gap = 8 * means[0] * means[1] * variance_numerator / (raw[2] * raw[3])
        assert second[(0, 1)] - marginal_third[(0, 1)] == exact_gap


def main():
    values = (Fraction(1, 3), Fraction(2, 3), Fraction(1))
    spectra = [spectrum for rank in (1, 2, 3)
               for spectrum in combinations_with_replacement(values, rank)]
    pairs = list(product(spectra, repeat=2))
    triples = list(product(spectra[:7], repeat=3))
    for case in (*pairs, *triples):
        check_case(case)
    print(f"{len(pairs)} two-class and {len(triples)} three-class cases passed exactly.")

    nonconstant = (Fraction(1, 2), Fraction(1))
    twin = (nonconstant, nonconstant)
    first, second, third = (notebook(twin, n) for n in (1, 2, 3))
    assert first == drop_last(second, 2)
    print("Twin nonconstant spectra: first marginal preserved, ordered distinct pair",
          second[(0, 1)], "versus", drop_last(third, 2)[(0, 1)])
    fourth = notebook(twin, 4)
    assert third != drop_last(fourth, 2)

    unequal_ranks = ((Fraction(1, 2),),
                     (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(0)))
    check_case(unequal_ranks)
    assert notebook(unequal_ranks, 4) == notebook((unequal_ranks[0], unequal_ranks[1][:-1]), 4)
    assert notebook(unequal_ranks, 3) == drop_last(notebook(unequal_ranks, 4), 2)
    print("Unequal ranks at common scale, including a silent direction, passed through horizon four.")


if __name__ == "__main__":
    main()
