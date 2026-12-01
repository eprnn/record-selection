"""Exact spherical polynomial moments and the qubit overlap horizon."""

import math
from fractions import Fraction as F
from itertools import product

import sympy as sp


def sphere_moment(powers):
    if any(i % 2 for i in powers):
        return F(0)
    half = sum(powers) // 2
    top = math.prod(math.prod(range(1, i, 2)) for i in powers)
    bottom = math.prod(len(powers) + 2*j for j in range(half))
    return F(top, bottom)


def average(polynomial, coordinates):
    terms = sp.Poly(polynomial, *coordinates).terms()
    return sum(coeff * sphere_moment(powers) for powers, coeff in terms)


def verify_qubit(dimension):
    xyz = sp.symbols(f'x:{dimension}', real=True)
    x, z = xyz[0], xyz[-1]
    m, d, t, b, c = sp.symbols('m d t b c', real=True)
    s = m + d*z
    plus = t*s + b*z + c*x
    mean = lambda poly: average(poly, xyz)
    second, third = mean(s**2), mean(s**3)
    one_prefix = mean(plus*s**2) / third - mean(plus*s) / second
    predicted = b*d*m*(m*m-d*d/dimension)/(dimension*second*third)
    assert sp.cancel(one_prefix - predicted) == 0
    pair = mean(plus**2)/second - mean(plus**2*s)/third
    gap = 2*c**2*d**2/(dimension**2*(m**2+d**2/dimension)*(m**2+3*d**2/dimension))
    assert sp.cancel(pair.subs(b, 0) - gap) == 0

    values = {m: F(3,4), d: F(1,4), t: F(1,2), b: 0, c: F(1,8)}
    raw = [plus.subs(values), (s-plus).subs(values)]
    retained = s.subs(values)
    def word(prefix, horizon):
        numerator = sp.prod(raw[i] for i in prefix) * retained**(horizon-len(prefix))
        return mean(numerator) / mean(retained**horizon)
    assert all(word((i,), 1) == word((i,), 2) for i in (0,1))
    q2, q3 = word((0,0), 2), word((0,0), 3)
    assert q2-q3 == gap.subs(values) and q2 > q3
    assert sum(word(p, 3) for p in product((0,1),repeat=2)) == 1
    print(f'Bloch dimension {dimension}: Q2(++)={q2}, prefix Q3(++)={q3}, gap={q2-q3}.')


if __name__ == '__main__':
    verify_qubit(2)
    verify_qubit(3)
