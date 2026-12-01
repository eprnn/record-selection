"""Exact population-law controls, using real-coordinate Wick moments."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import prod


def multiply(first, second):
    result = defaultdict(int)
    for a, x in first.items():
        for b, y in second.items():
            result[tuple(sorted(a + b))] += x * y
    return result


def gaussian_moment(indices):
    return prod(prod(range(1, indices.count(i), 2)) if indices.count(i) % 2 == 0 else 0
                for i in set(indices))


@cache
def sphere_moment(indices, dimension):
    radial = prod(dimension + offset for offset in range(0, len(indices), 2))
    return Fraction(gaussian_moment(indices), radial)


def selected_laws(field, ambient, length):
    # All effects have a common factor 1/16. Off-diagonal A and C, and
    # the imaginary B and C terms in the complex field, check realification.
    forms = [{(0, 0): 3, (1, 1): 1, (0, 1): 2},
             {(0, 0): 2, (1, 1): 2},
             {(0, 0): 3, (1, 1): 1, (0, 1): -2}]
    dimension = ambient
    if field == "complex":
        dimension *= 2
        for form in forms:
            form.update({tuple(i + ambient for i in term): value for term, value in form.copy().items()})
        for form, sign in ((forms[1], 1), (forms[2], -1)):
            form[0, 1 + ambient] = 2 * sign
            form[1, ambient] = -2 * sign

    def integral(form):
        return sum(value * sphere_moment(term, dimension) for term, value in form.items())

    @cache
    def integral_word(sorted_word):
        form = {(): 1}
        for label in sorted_word:
            form = multiply(form, forms[label])
        return integral(form)

    words = {word: integral_word(tuple(sorted(word))) for word in product(range(3), repeat=length)}
    total = sum(words.values())
    return {word: value / total for word, value in words.items()}


def check_padding():
    for field in ("real", "complex"):
        laws = {length: selected_laws(field, 2, length) for length in range(1, 6)}
        for ambient in (5, 6):
            for length, law in laws.items():
                assert selected_laws(field, ambient, length) == law
        for length, law in laws.items():
            assert sum(law.values()) == 1 and min(law.values()) > 0
            assert all(value == law[word[::-1]] for word, value in law.items())
        drift = sum(laws[2][0, other] for other in range(3)) - laws[1][0,]
        assert drift != 0
        print(f"{field}: all words through five invariant under two silent paddings; shared-draw one-label drift {drift}")


def check_individual_independence():
    values = (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2))
    proposals = list(permutations(values))
    even = [proposals[i] for i in (0, 3, 4)]
    odd = [proposals[i] for i in (1, 2, 5)]
    for i in range(3):
        assert sorted(row[i] for row in even) == sorted(row[i] for row in odd)
    s = (Fraction(1, 3), Fraction(2, 3))

    def event(horizon):
        total = sum(survival**horizon for survival in s)
        return sum(survival**horizon * sum(row[0]**2 * row[1] for row in rotations) / 3
                   for survival, rotations in zip(s, (even, odd))) / total

    drift = event(4) - event(3)
    assert drift == Fraction(2, 12393)
    print(f"all scalar shares independent of survival in an abstract latent law; joint deletion drift {drift}")


if __name__ == "__main__":
    check_padding()
    check_individual_independence()
