"""Reciprocal-difference and sum bounds. Use at 130<=log p<=132."""

from linecode import *
import linecode

primes = [p for p in range(2, 1000) if all(p % i for i in range(2, isqrt(p) + 1))]


# T minimal. After k largest binary splits, if residual >=T, last score z*>= min h for which 2 sum floor(h/log p) log p on p<=exp(h) >= T.
# improved: if residual small primes <=h, after next steps at most 2f log p per p.
@cache
def hsize():
    x = [0]
    for m in range(1, 200):
        h = F(m, 32)
        cap = sum(2 * floor(h / ll(p)) * lu(p) for p in primes if ll(p) <= h)
        x.append(ceil(4 * cap))
    assert lu(500) > F(198, 32)
    return x


from bisect import bisect_left


@cache
def deterministic(H):
    return F(bisect_left(hsize(), H) - 1, 32)


@cache
def newcases():
    pairs = [(n, k) for k in range(1, 26) for n in (2, 3, 4, 5, 7, 9, 11, 13, 15, 17, 21, 25)]

    def new(n):
        m = n * (n - 1) // 2
        c = F(m, n * n // 4)
        h = (n * lu(n) + 2 * (n - 1) * lu(2)) / m
        return c, cut(ll(4) - h, 8), cut(ll(16 / span**2) - h, 8)

    return tuple((k, n, *new(n)) for n, k in pairs)


from itertools import accumulate
import math


@cache
def nextS(H):
    z = deterministic(H)
    data = []
    for p in primes[:120]:
        a = ceil(z / lu(p))
        if a < 1:
            a = 1
        for j in [a] + [(2 * a - 1) * i for i in (1, 2, 4, 8)]:
            data.append(cut(j * ll(p), 6))
    vals = sorted(data)[:80]
    assert vals[-1] < min(ll(primes[120]), 16 * ll(2))
    return tuple(accumulate(vals))
