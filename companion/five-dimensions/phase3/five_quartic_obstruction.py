# /// script
# requires-python = ">=3.10"
# dependencies = ["sympy==1.14.0"]
# ///
"""Independent quartic determinant and singular five-singleton pencil checks."""

from math import comb

import sympy as sp


def product(a, b):
    return [sp.expand(sum(a[i] * b[j - i] for i in range(j + 1))) for j in range(4)]


def obstruction(p, elementary, beta):
    """Only the first four tilt coefficients enter the fourth-mark test."""
    power = [None] + [[comb(k + j - 1, j) * p[k + j] for j in range(4)]
                      for k in range(1, 5)]
    moments = [[1, 0, 0, 0]]
    for k in range(1, 5):
        terms = [product(moments[k-j], power[j]) for j in range(1, k + 1)]
        moments.append([sp.expand(beta * sum(values) / k) for values in zip(*terms)])
    tilt_den = [(-1)**i * elementary[i] for i in range(4)]
    u = product(tilt_den, product(moments[2], moments[2]))
    v = product(tilt_den, moments[4])
    return sp.factor(u[2] * v[3] - u[3] * v[2])


def mixed():
    q, y, z = sp.symbols("q y z")
    a = q**2
    nodes = [a, (1 - q) / 2, (1 + q) / 2, a + sp.Rational(1, 2), a + sp.Rational(1, 2)]
    elementary = sp.Poly(sp.prod(z + x for x in nodes), z).all_coeffs()
    powers = [sp.expand(sum(x**k for x in nodes)) for k in range(8)]
    for beta in [sp.Rational(1, 2), sp.Integer(1)]:
        delta = sp.Poly(obstruction(powers, elementary, beta), q)
        assert all(k >= 6 and k % 2 == 0 for (k,), _ in delta.terms())
        reduced = sp.Poly(sum(c * y**((k - 6) // 2) for (k,), c in delta.terms()), y)
        assert reduced.degree() == 8
        for left, right in [(0, sp.Rational(1, 4)), (sp.Rational(1, 4), 1)]:
            test = reduced.transform(sp.Poly(left + right*y, y), sp.Poly(1 + y, y))
            assert all(c > 0 for c in test.all_coeffs())
        print(f"mixed, beta={beta}: determinant strictly positive for 0<q<1")


def singular():
    b, c, d, e, x = sp.symbols("b c d e x")
    coefficients = [1, 1, b, c, d, e]
    p = [sp.Integer(5)]
    for k in range(1, 9):
        lower = sum((-1)**(i-1)*coefficients[i]*p[k-i] for i in range(1, min(k, 6)))
        last = (-1)**(k-1)*k*coefficients[k] if k <= 5 else 0
        p.append(sp.expand(lower + last))
    f = x**5 - x**4 + b*x**3 - c*x**2 + d*x - e
    weights = sp.Poly(sp.diff(f, x), x).all_coeffs()
    equations = [sp.expand(sum(w*p[k+4-i] for i, w in enumerate(weights))) for k in [2, 3]]
    pencil = sp.Matrix([[eq.coeff(v) for v in (d, e)] for eq in equations])
    rank_loss = sp.factor(pencil.det())
    assert rank_loss == -320*b**2 + 76*b + 240*c + 1
    c_sing = sp.solve(rank_loss, c)[0]
    e_sing = sp.solve(equations[0], e)[0].subs(c, c_sing)
    remaining = sp.factor(equations[1].subs(c, c_sing).subs(e, e_sing))
    assert sp.factor(192000*remaining - (4*b-1)**2*(60*b-23)*(80*b-29)**2) == 0
    assert c_sing.subs(b, sp.Rational(1, 4)) == 0
    for bv in [sp.Rational(29, 80), sp.Rational(23, 60)]:
        power = [z.subs({b: bv, c: c_sing.subs(b, bv), e: e_sing.subs(b, bv)})
                 for z in p]
        def_minor = lambda k: sp.factor(sp.Matrix(k, k, lambda i, j: power[i+j]).det())
        if bv == sp.Rational(29, 80):
            h = 8000*d - 27
            assert sp.factor(def_minor(3) + 3*h/16000) == 0
            assert sp.factor(def_minor(5) - h**3*(25600*d-81)**2/1310720000000000000) == 0
        else:
            h = 1125*d - 7
            assert sp.factor(def_minor(3) + 2*h/3375) == 0
            assert sp.factor(def_minor(4) - h**2*(115200*d-727)/455625000) == 0
            assert sp.Rational(7,1125) < sp.Rational(727,115200)
    print("five distinct positive roots: all three singular pair pencils impossible")


if __name__ == "__main__":
    mixed()
    singular()
