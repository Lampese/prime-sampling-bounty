"""All variables are fractions. Continuous density checks for D14."""

from arithmetic import *
from math import comb, factorial
from itertools import product


@cache
def profile(widths):
    n = len(widths) - 1

    def knot(bs):
        return sum(w * (b - F(1, 2)) for w, b in zip(widths, bs))

    sc = prod(widths) * factorial(n)
    return n, tuple(
        (knot(bits), F((-1) ** sum(bits), 1) / sc) for bits in product([0, 1], repeat=n + 1)
    )


def at(widths, t=0):
    n, k = profile(widths)
    return sum(c * max(t - a, 0) ** n for a, c in k)


def mult(a, b):
    z = [F(0)] * (len(a) + len(b) - 1)
    for j, v in enumerate(a):
        for i, u in enumerate(b):
            z[i + j] += v * u
    return z


def integral(widths, r):
    n, k = profile(widths)
    knots = sorted({a for a, c in k if a >= 0} | {F(0)})
    s = F(0)
    for a, b in zip(knots, knots[1:]):
        f = [comb(n, j) * sum(c * (-x) ** (n - j) for x, c in k if x <= a) for j in range(n + 1)]
        v = [F(1)]
        for _ in range(r):
            v = mult(v, f)
        for j, x in enumerate(v):
            s += 2 * x * (b ** (j + 1) - a ** (j + 1)) / (j + 1)
    return s


def root8(x):
    a = isqrt(floor(x * 10**100))
    return F(a, 10**50), F(a + 1, 10**50)


def weighted(widths):
    # 3/2 int_0^1 R d sqrt t. Use directed roots.
    n, k = profile(widths)
    knots = sorted({a for a, c in k if a >= 0} | {F(0)})
    s = F(0)
    for a, b in zip(knots, knots[1:]):
        f = [comb(n, j) * sum(c * (-x) ** (n - j) for x, c in k if x <= a) for j in range(n + 1)]
        for j, x in enumerate(f):
            s += x * (b**j * root8(b)[x >= 0] - a**j * root8(a)[x < 0]) / (2 * j + 1)
    return s * F(3, 2)


@cache
def verify(debug=False):
    f = F(5, 8)
    g = F(3, 8)
    e = F(1, 10**15)
    A = (f, g)
    W = (F(1), F(1), f, f)
    vals = at(A + A), weighted(A + A), integral(W, 2), integral(W, 6), at(A + W), at(A + W[2:])
    if debug:
        print([float(x) for x in vals])
    assert vals[0] == F("1.28") and vals[1] + e < F("1.16")
    assert vals[2] + e < F(".5725") and vals[3] + e < F(".13074")
    assert vals[4] - e > F(".7322") and vals[5] == F("1.152")
    return True


if __name__ == "__main__":
    verify(True)
