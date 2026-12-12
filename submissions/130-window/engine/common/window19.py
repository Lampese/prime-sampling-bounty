"""Uniform A-norm of the integrated log-six window. Fixed-point, unnormalized FFT."""

from fractions import Fraction as F
from math import isqrt, ceil
from arithmetic import ll, lu, ru

S = 10**26
N = 1296 * 8
M = 1 << 18


def twiddles():
    # x_k=2 sin(pi/2^k). x_{k+1}=sqrt(2-sqrt(4-x_k^2)).
    # Work in exact fixed-point intervals before converting to S.
    A = 10**65
    x = y = 2 * A
    tab = {}
    for k in range(1, M.bit_length()):
        # cos(2*pi/2^k)=1-x^2/2, sin(2*pi/2^k)=x sqrt(4-x^2)/2
        a, b = isqrt(4 * A * A - y * y), isqrt(4 * A * A - x * x) + 1
        if k == 1:
            b = 0
        c = (2 * A * A - y * y) * S // (2 * A * A)
        s = x * a * S // (2 * A * A)
        assert (2 * A * A - x * x) * S <= (c + 2) * 2 * A * A and y * b * S <= (s + 2) * 2 * A * A
        tab[1 << k] = (c, s)
        x, y = isqrt(A * (2 * A - b)), isqrt(A * (2 * A - a)) + 1
    return tab


def points():
    # Exact knots at 1/1296, 1/216, 1/6 and 1.
    a = [0] * M
    for i in range(9, N):
        r = min(F(N, i), F(6), F(i, 8))
        t = F(6, 5) * ll(r)
        n = t.numerator * S // t.denominator
        assert 0 <= n <= 3 * S and 6 * S * lu(r) <= 5 * (n + 2)
        a[i] = n
    return a


def bound():
    w = twiddles()
    a = points()
    b = [0] * M
    j = 0
    for i in range(1, M):
        k = M // 2
        while j & k:
            j ^= k
            k //= 2
        j ^= k
        if i < j:
            a[i], a[j] = a[j], a[i]
    for step, (c, s) in w.items():
        h = step // 2
        u = S
        v = 0
        for j in range(h):
            for i in range(j, M, step):
                k = i + h
                x = (u * a[k] - v * b[k]) // S
                y = (v * a[k] + u * b[k]) // S
                a[i], a[k] = a[i] + x, a[i] - x
                b[i], b[k] = b[i] + y, b[i] - y
            u, v = (c * u - s * v) // S, (s * u + c * v) // S
    # Error per butterfly output in the final transform is < 1e-10, see note.
    avg = F(sum(isqrt(x * x + y * y) + 1 for x, y in zip(a, b, strict=True)), S * M) + F(1, 10**10)
    p = F(314, 100)
    q = F(22, 7)
    poly = avg / (1 - (q * N / M) ** 2 / 8)
    err = F(6, 5) * ru(F(1, 3) / (8 * p) ** 3)
    # ||x phi||^2 <= 1.44*2/27; ||(x phi)'||^2 <= 1.44 (5/6+5/1296).
    deriv = 2 * q * ru(ru(F(36, 25) ** 2 * F(2, 27) * (F(5, 6) + F(5, 1296))))
    total = poly + err + deriv / 129
    print(
        "window19 fixed-point DFT, spline, residual, mesh correction, total",
        *(str(ceil(x * 10**9)) + "e-9" for x in (avg, poly, err, deriv / 129, total)),
    )
    assert total < F("5.39")
    return total


if __name__ == "__main__":
    bound()
