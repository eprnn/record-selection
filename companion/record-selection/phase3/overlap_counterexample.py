"""Exact delayed failure for overlapping effects; not an all-horizon counterexample."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod


def quadratic(dimension, terms):
    result = defaultdict(F)
    for i, j, coefficient in terms:
        powers = [0] * dimension
        powers[i] += 1
        powers[j] += 1
        result[tuple(powers)] += coefficient
    return result


def expected_product(forms, dimension):
    polynomial = {(0,) * dimension: F(1)}
    for form in forms:
        expanded = defaultdict(F)
        for left, a in polynomial.items():
            for right, b in form.items():
                expanded[tuple(x + y for x, y in zip(left, right))] += a * b
        polynomial = expanded
    return sum(
        coefficient * prod(prod(range(1, exponent, 2)) for exponent in powers)
        for powers, coefficient in polynomial.items()
        if all(exponent % 2 == 0 for exponent in powers)
    )


def main():
    weights = [F(1), F(1), F(1, 4), F(1, 4)]
    # In M-normalized coordinates, B has diagonal (3/4, 1/4, 3/4, 1/4)
    # and symmetric off-diagonal entries B[0,2] = B[2,0] = 1/4.
    # Its eigenvalues are 1, 1/2, 1/4, 1/4, hence both B and I-B are PSD.
    diagonal = [F(3, 4), F(1, 4), F(3, 4), F(1, 4)]
    survival = quadratic(4, [(i, i, weight) for i, weight in enumerate(weights)])
    label = quadratic(
        4, [(i, i, x * y) for i, (x, y) in enumerate(zip(weights, diagonal))]
        + [(0, 2, F(1, 4))]
    )
    other = {powers: survival.get(powers, 0) - label.get(powers, 0)
             for powers in survival.keys() | label.keys()}
    effects = [label, other]
    normalizers = {
        horizon: expected_product([survival] * horizon, 4)
        for horizon in range(1, 5)
    }

    def prefix_probability(word, horizon):
        forms = [effects[index] for index in word]
        forms.extend([survival] * (horizon - len(word)))
        return expected_product(forms, 4) / normalizers[horizon]

    for horizon in (2, 3):
        assert all(
            prefix_probability(word, horizon) == prefix_probability(word, horizon - 1)
            for word in product(range(2), repeat=horizon - 1)
        )
    triple_at_3 = prefix_probability((0, 0, 0), 3)
    triple_at_4 = prefix_probability((0, 0, 0), 4)
    assert triple_at_3 != triple_at_4
    print("Exact projectivity through horizon 3 with overlapping effects.")
    print(f"Three label-zero records at horizon 3: {triple_at_3}")
    print(f"Three label-zero prefix at horizon 4: {triple_at_4}")
    print(f"First drift: {triple_at_4 - triple_at_3}")


if __name__ == "__main__":
    main()
