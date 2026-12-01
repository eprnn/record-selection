"""Exact checks for the Hermitian corollary of the real record-selection theorem."""

import sympy as sp


def realify(matrix):
    real, imag = matrix.as_real_imag()
    return real.row_join(-imag).col_join(imag.row_join(real))


def coords(vector):
    real, imag = vector.as_real_imag()
    return real.col_join(imag)


def assert_quadratic_identity(matrix):
    x = sp.Matrix(sp.symbols("x:3", real=True))
    y = sp.Matrix(sp.symbols("y:3", real=True))
    z = x + sp.I * y
    value = (z.H * matrix * z)[0]
    real_value = (coords(z).T * realify(matrix) * coords(z))[0]
    assert sp.expand(value - real_value) == 0


def main():
    total = sp.Matrix([[2, sp.I, 0], [-sp.I, 2, 0], [0, 0, 0]]) / 3
    label = sp.diag(1, 0, 0) / 6
    assert total.is_hermitian and label.is_positive_semidefinite
    assert (total - label).is_positive_semidefinite
    assert total * label != label * total
    for matrix in (total, label, total - label):
        assert_quadratic_identity(matrix)
        eigenvalues = matrix.eigenvals()
        assert realify(matrix).eigenvals() == {v: 2 * mult for v, mult in eigenvalues.items()}
    assert realify(total * label) == realify(total) * realify(label)

    # Joint moments of two Hermitian quadratic forms have complex coefficient 1.
    one = label.trace() / total.trace()
    two = (label.trace() * total.trace() + (label * total).trace()) / (
        total.trace() ** 2 + (total * total).trace()
    )
    real_label, real_total = realify(label), realify(total)
    real_two = (real_label.trace() * real_total.trace() + 2 * (real_label * real_total).trace()) / (
        real_total.trace() ** 2 + 2 * (real_total * real_total).trace()
    )
    assert (one, two, real_two - one) == (sp.Rational(1, 8), sp.Rational(3, 26), -sp.Rational(1, 104))

    flat = sp.diag(1, 1, 0)
    phase_vector = sp.Matrix([1, sp.I, 0])
    phase_effect = phase_vector * phase_vector.H / 2
    assert phase_effect.is_positive_semidefinite and (flat - phase_effect).is_positive_semidefinite
    assert realify(flat) ** 2 == realify(flat) and realify(flat).rank() == 4
    assert realify(total / 3) == realify(total) / 3

    # Double the list of real eigenvalues in the real third-moment gap.
    p1, p2, p3 = sp.symbols("p1 p2 p3", positive=True)
    real_gap = 8 * (p1 * p3 - p2**2) / (p1 * (p1**2 + 2 * p2))
    doubled = real_gap.subs({p1: 2*p1, p2: 2*p2, p3: 2*p3}, simultaneous=True)
    complex_gap = 2 * (p1 * p3 - p2**2) / (p1 * (p1**2 + p2))
    # The real calculation uses twice the complex radial mean after realification.
    assert sp.simplify(doubled / 2 - complex_gap) == 0
    print("Hermitian forms and doubled spectra verified exactly. Prefix probabilities:", one, two)


if __name__ == "__main__":
    main()
