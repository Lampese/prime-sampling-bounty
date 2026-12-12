"""Recreate W19b by increasing-prime recursion."""

import json, subprocess, sys
from itertools import accumulate, combinations, product
from functools import cache
from math import gcd, comb, isqrt, prod, ceil, floor, log, sin, cos, exp, pi, fsum
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from tempfile import TemporaryDirectory
from pathlib import Path

here = Path(__file__).resolve().parent


def read(n):
    return json.loads((here / n).read_text())


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def support():
    lines = read("soft19.json")
    with TemporaryDirectory() as td:
        exe = Path(td) / "sets"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", str(here / "check19sets.cpp"), "-o", str(exe)], check=True
        )
        dat = "".join(str(t) + " " + str(k) + "\n" for t, k, *_ in lines)
        s = subprocess.run([str(exe)], input=dat, text=True, check=True, capture_output=True).stdout
        assert [list(map(int, row.split())) for row in s.splitlines()] == lines
    print(
        "W19b squarefree products by prime recursion", len(lines), "rows, largest set", lines[-1][2]
    )
    # Period of first-order modulations. Evaluate on each divisibility pattern.
    cnt = 0
    for K, T in [(8, 5), (16, 10), (24, 6), (26, 14), (40, 15)]:
        ps = [q for q in range(2, K + 1) if prime(q) and q <= T]
        rows = []
        for n in range(1, K + 1):
            A = [q for q in ps if n % q == 0]
            v = prod(q - 1 for q in A)
            if v < T and prod(A) == n:
                rows.append((F(T - v, v), A, v))
        normal = sum(t for t, a, v in rows)
        sec = sum(t * t * v for t, a, v in rows)
        coeff = sum(t * v for t, a, v in rows)
        assert coeff == T * len(rows) - sum(v for t, a, v in rows)
        one = two = 0
        for tag in product((0, 1), repeat=len(ps)):
            S = set(q for q, r in zip(ps, tag) if r)
            mass = prod(F(1 if q in S else q - 1, q) for q in ps)
            # mu(n)c_n(x) is +1 at gcd=1; a prime divisor q changes it to 1-q.
            x = sum(t * prod(1 - q for q in a if q in S) for t, a, v in rows)
            if not S:
                assert x == normal
            one += mass * x
            two += mass * x * x
            cnt += 1
        assert one == T - 1 and two == sec
    print("Direct Ramanujan-square identities", cnt, "patterns")
