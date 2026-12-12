"""One seed bound on [130,131]. See (W19a), (S19) and start19.cpp."""

from fractions import Fraction as F
from math import isqrt, prod, ceil, floor
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess

home = Path(__file__).resolve().parent


def exp_bounds(t):
    # Rational Taylor sum and geometric bound on the remaining terms.
    s = x = F(1)
    for k in range(1, 401):
        x = x * t / k
        s += x
    return s, s + x * t / (401 - t)


def inputs():
    t = F(1, 10**10)
    a, b = exp_bounds(10)
    assert 22026 < a < b < 22027 and exp_bounds(9)[1] < 129**2
    X = exp_bounds(130)[0] * (1 - t) / 129
    N = X * 215 / 216 - F("2.16")
    assert N > F(".99537") * X > 0
    assert F("2.16") * (16 + F(8, 35)) / (F(8, 35) * N) < F(1, 10**52)
    assert 2 * 16 * F("5.39") * 129 / (exp_bounds(65)[0] * (1 - t) * F(".99537")) < F(132, 10**26)


def run(exe, M):
    U = 10**16
    roots = []
    for i in range(M):
        x = 10**24
        y = 2 * x
        t = pow(x, M) << i
        while x < y:
            b = (x + y) // 2
            if pow(b, M) >= t:
                y = b
            else:
                x = b + 1
        roots.append(x)
    assert all((x - 1) ** M < 10 ** (24 * M) << i <= x**M for i, x in enumerate(roots))
    PS = [q for q in range(2, 22027) if all(q % d for d in range(2, isqrt(q) + 1))]
    assert PS[:4] == [2, 3, 5, 7] and prod(PS[:35]) > exp_bounds(131)[1]
    ps = PS[4:]
    a = F(U, 10**52)
    c = F(U * 132, 10**26)
    rows = []
    i = 0
    h = 0
    while True:
        t = F(roots[i % M] << (i // M), 10**24)
        p = ceil(t * a)
        y = min(32 * U, ceil(t * c))
        if p > U:
            break
        if p + y <= U:
            assert i == h
            h += 1
        rows.append(f"{p} {y}")
        i += 1
    assert rows[-1].endswith(" " + str(32 * U)) and (i, h) == (49750, 22846)
    data = [f"{M} {i} {h} {len(ps)}", *rows]
    shift = lambda q: (q**M - 1).bit_length()
    g = F(1)
    for q in [1] + PS[:34]:
        if q > 1:
            g *= F(q - 1, q)
        data.append(f"{q} {shift(q)} {floor(U * g)} {ceil(U * g)}")
    data.extend(f"{q} {shift(q)}" for q in ps)
    z = subprocess.run(
        [str(exe)], input="\n".join(data) + "\n", text=True, check=True, capture_output=True
    )
    u, l = map(int, z.stdout.split())
    price = 253 * F(8, 35) * (u - l / g) / U
    assert (u, l) == (2454994715530047, 273068848938134)
    result = ceil(10**13 * price)
    print(
        "S19 single seed, mesh, arithmetic and mixed lengths, upper, lower, cost in 1e-13",
        M,
        i,
        h,
        u,
        l,
        result,
    )
    assert result == 172643055702
    return result
