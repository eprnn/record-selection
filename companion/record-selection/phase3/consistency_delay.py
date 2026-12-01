"""Exact finite-horizon tests for tilted retained-record laws."""

from fractions import Fraction
from itertools import product
from math import comb, factorial


def delayed_law(horizon):
    """Uniform retention nodes and conditional probabilities of label one."""
    nodes = [Fraction(j + 1, horizon + 1) for j in range(horizon + 1)]
    coefficients = [
        (-1) ** (horizon - j) * comb(horizon, j) / node
        for j, node in enumerate(nodes)
    ]
    perturbation = Fraction(1, 4) / max(map(abs, coefficients))
    return nodes, coefficients, perturbation


def q_probability(word, nodes, label_probabilities):
    """Normalize the joint pass-and-word masses across equally likely nodes."""
    retention = [node ** len(word) for node in nodes]
    # The latent probability vector is deterministic, so mixed words vanish.
    if len(set(word)) != 1:
        return Fraction(0)
    probabilities = label_probabilities if word[0] else [
        1 - prob for prob in label_probabilities
    ]
    return sum(mass * prob for mass, prob in zip(retention, probabilities)) / sum(retention)


def check(horizon):
    nodes, coefficients, perturbation = delayed_law(horizon)
    labels = [Fraction(1, 2) + perturbation * c for c in coefficients]
    assert all(Fraction(1, 4) <= prob <= Fraction(3, 4) for prob in labels)
    assert all(
        sum(c * node**n for c, node in zip(coefficients, nodes)) == 0
        for n in range(1, horizon + 1)
    )
    first_nonzero = sum(
        c * node ** (horizon + 1) for c, node in zip(coefficients, nodes)
    )
    assert first_nonzero == Fraction(factorial(horizon), (horizon + 1) ** horizon)
    for n in range(1, horizon + 1):
        for word in product(range(2), repeat=n):
            expected = Fraction(1, 2) if len(set(word)) == 1 else 0
            assert q_probability(word, nodes, labels) == expected

    word = (1,) * horizon
    drift = (
        q_probability(word + (1,), nodes, labels)
        + q_probability(word + (0,), nodes, labels)
        - q_probability(word, nodes, labels)
    )
    assert drift == perturbation * first_nonzero / sum(
        node ** (horizon + 1) for node in nodes
    )
    assert drift > 0
    for length in (1, horizon, horizon + 1):
        probe = (1,) * length
        assert q_probability(probe, nodes + [0], labels + [1]) == q_probability(
            probe, nodes, labels
        )
    print(f"H={horizon}: all marginals agree through H, next drift +{drift}")


if __name__ == "__main__":
    for horizon in (1, 2, 3, 5, 8, 12):
        check(horizon)
