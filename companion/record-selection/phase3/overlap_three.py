#!/usr/bin/env python3
"""Exact noncommuting false positive for the three-success notebook test."""

from functools import lru_cache
from itertools import product
from math import prod

import sympy as sp


def gaussian_mean(expression, coordinates):
    """Integrate a polynomial against independent standard real Gaussians."""
    def moment(power):
        if power % 2:
            return 0
        return prod(range(1, power, 2))

    terms = sp.Poly(sp.expand(expression), *coordinates).terms()
    return sp.simplify(sum(coefficient * prod(moment(k) for k in powers)
                           for powers, coefficient in terms))


def main():
    root_seven = sp.sqrt(7)
    total = sp.diag(3, 2, 1)
    difference = sp.Matrix([[0, root_seven / 2, sp.Rational(1, 2)],
                            [root_seven / 2, 0, 0], [sp.Rational(1, 2), 0, 0]])
    effects = [(total + difference) / 6, (total - difference) / 6]
    assert effects[0] * effects[1] != effects[1] * effects[0]
    assert all(effect.is_positive_definite for effect in effects)
    assert (sp.eye(3) - sum(effects, sp.zeros(3))).is_positive_semidefinite
    x = sp.symbols("x:3", real=True)
    vector = sp.Matrix(x)
    survival = (vector.T * total * vector)[0]
    contrast = (vector.T * difference * vector)[0]
    assert sp.simplify((difference**2 * total).trace() / (difference**2).trace()) == sp.Rational(39, 16)
    assert contrast.subs(dict(zip(x, (1, 0, 0)))) == 0
    assert contrast.subs(dict(zip(x, (1, 1, 0)))) == root_seven

    @lru_cache(maxsize=None)
    def record_probability(length, plus_count):
        # Dividing each weight by three would cancel in this normalized law.
        numerator = gaussian_mean((survival + contrast)**plus_count
                                  * (survival - contrast)**(length - plus_count), x)
        return numerator / (2**length * gaussian_mean(survival**length, x))

    for length in (1, 2):
        for word in product((0, 1), repeat=length):
            count = sum(word)
            assert record_probability(length, count) == (
                record_probability(length + 1, count) + record_probability(length + 1, count + 1))

    second_pair = record_probability(2, 1)
    third_pair = record_probability(3, 1) + record_probability(3, 2)
    fourth_pair = sum(record_probability(4, 1 + sum(word)) for word in product((0, 1), repeat=2))
    assert second_pair == third_pair == sp.Rational(7, 32)
    assert fourth_pair != third_pair
    print("Positive noncommuting effects, and first three horizons consistent.")
    print(f"Ordered distinct-pair probabilities at horizons 2, 3, 4: "
          f"{second_pair}, {third_pair}, {fourth_pair}")
    print(f"Fourth-horizon discrepancy: {fourth_pair - third_pair}")
    for length in (2, 3, 4):
        print(length, gaussian_mean(survival**length, x),
              gaussian_mean(contrast**2 * survival**(length - 2), x))


if __name__ == "__main__":
    main()
