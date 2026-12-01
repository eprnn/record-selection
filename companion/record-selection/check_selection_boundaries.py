"""Exact Dirichlet moments for the three-dimensional examples and rank-two mixed-state control."""
from fractions import Fraction as Q
from math import prod


def rising(value, n):
    return prod(value + k for k in range(n))


def mul(a, b):
    out = {}
    for x, c in a.items():
        for y, d in b.items():
            z = tuple(sorted(x + y))
            out[z] = out.get(z, 0) + c*d
    return out


def power(a, n):
    out = {(): Q(1)}
    for _ in range(n):
        out = mul(out, a)
    return out


def moment(a, beta, rank=None):
    out = Q(0)
    for powers, coeff in a.items():
        term = coeff * prod(rising(beta, powers.count(i)) for i in set(powers))
        if rank is not None:
            term /= rising(beta*rank, len(powers))
        out += term
    return out


for beta in (Q(1, 2), Q(1)):
    label = {(): Q(1), (0,): Q(-1)}
    total = {(): Q(1), (2,): Q(1)}
    probs = [moment(mul(power(label, 2), power(total, h-2)), beta, 3)
             / moment(power(total, h), beta, 3)
             for h in (2, 3)]
    assert probs == ([Q(2, 7), Q(5, 18)] if beta == Q(1, 2) else [Q(3, 11), Q(7, 26)])
    print("mixed", beta, *probs, "gap", probs[1]-probs[0])


def ratios(beta, diag_m, diag_d, cross_squares):
    total = {(i,): Q(x) for i, x in enumerate(diag_m)}
    v_diag = {(i,): Q(x) for i, x in enumerate(diag_d)}
    v_second = mul(v_diag, v_diag)
    for pair, square in cross_squares.items():
        v_second[pair] = v_second.get(pair, 0) + 2 * square / beta
    return [moment(mul(v_second, power(total, h-2)), beta) / moment(power(total, h), beta)
            for h in (2, 3, 4)]


for beta, weight_square, expectation in (
    (Q(1, 2), Q(7, 4), [Q(1,8), Q(1,8), Q(109,888)]),
    (Q(1), Q(1), [Q(1,20), Q(1,20), Q(179,3612)]),
):
    report = ratios(beta, (3, 2, 1), (0, 0, 0), {(0,1): weight_square, (0,2): Q(1,4)})
    assert report == expectation
    unlike = [(1-r)/4 for r in report]
    print("three-spin-form", beta, report, "unlike", unlike, "gap", unlike[2]-unlike[1])

wrong_3 = ratios(Q(1), (3, 2, 1), (0, 0, 0), {(0,1): Q(7,4), (0,2): Q(1,4)})
wrong_4 = ratios(Q(1), (1, 1, 2, 2), (1, -1, 2, -2), {(0,2): Q(1), (1,3): Q(1)})
assert wrong_3[:2] == [Q(2,25), Q(29,360)]
assert wrong_4[:2] == [Q(7,23), Q(11,36)]
print("unmodified real examples in complex field", wrong_3[:2], wrong_4[:2])
