"""Exact arithmetic constants for the 2+3 four-mark collision exclusion."""

from fractions import Fraction as Q
from math import comb, factorial, prod


def rising_coefficient(x, degree):
    return prod(x + i for i in range(degree)) / factorial(degree)


def cauchy_shift_bound(degree):
    # Errors in y=u-3 have bounds 2^(j+1) E for coefficient j.
    return max(sum(2**(j + 1) * comb(j, i) * 3**(j - i)
                   for j in range(i, degree + 1)) for i in range(degree + 1))


def profile(beta):
    low, high, cross = 2 + 4 * beta, 3 + 9 * beta, 6 * beta
    d0 = rising_coefficient(2 * beta, 4)
    d1 = rising_coefficient(2 * beta, 3) * 3 * beta
    d4 = rising_coefficient(3 * beta, 4)
    cofactor = (d1 + 108 * d4, 81 * d4 - d0, -108 * d0 - 81 * d1)
    ideal = (low**2 / 8, low * cross / 2, high**2 / 8)
    det = beta * (1 + beta) * sum(x * y for x, y in zip(ideal, cofactor))
    distance = abs(det) / sum(map(abs, cofactor))
    assert distance > 4 * 10**14 * Q(1, 10**16)
    return distance


if __name__ == "__main__":
    # Worst-case bound for the tilted moment coefficient at each order.
    for k, c, upper in [(2, 1, 10**6), (4, 25**4, 5 * 10**11)]:
        error = comb(4 + k, k) * k * (200**(k - 1) * 100 + c * 8**(k - 1) * 4)
        assert error <= upper
        print(f"order {k}: contour error at most {error} times epsilon")
    assert cauchy_shift_bound(2) == 86 and cauchy_shift_bound(3) == 518
    assert profile(Q(1, 2)) == Q(10647, 88975)
    assert profile(Q(1)) == Q(1908, 2177)
    print("Exact distances to the quartic constraint plane:")
    print("real", profile(Q(1, 2)), "complex", profile(Q(1)))
