"""Positive-integer sieves for projected bilinear steps.
No prior estimates, old arithmetic scripts, or network resources are used.
"""

from pathlib import Path
import sys, json
from fractions import Fraction as R
from functools import cache
from math import comb, isqrt, prod, floor, ceil
from itertools import accumulate
from bisect import bisect_right

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "upper"))
import number20 as ar
from number20 import D, low, high, add, sub, mul, div, neg, el, eu, lu, ll, rt

UNIT = 10**24
V = D(UNIT)
FILT = 32
CELLS = 128
MXL = 28
BANDS = tuple(map(R, ("10", "13", "15.5", "17.5", "20", "22", "23", "25")))


def up(a, b):
    return (a + b - 1) // b


def ud(value):
    return ceil(value * V)


def dd(value):
    return floor(mul(value, V))


@cache
def base():
    assert 8886110 < el(16) < eu(16) < 8886111
    return ar.sieve(8886110)


@cache
def index(a):
    if a == 0:
        return 0
    assert 0 < a <= 16
    t = floor(el(low(a)))
    assert floor(eu(high(a))) == t
    return bisect_right(base(), t)


@cache
def block(a, b):
    # Sum 1/p, count, sum 1/p^2. Uniform over real endpoints.
    assert 0 <= a < b <= 25 and (b <= 16 or a >= 16)
    if b <= 16:
        primes = base()[index(a) : index(b)]
        h = sum(UNIT // p for p in primes)
        h2 = sum(up(UNIT, p * p) for p in primes)
        return h, h + len(primes), len(primes), h2
    x = low(a)
    y = high(b)
    H = lu(y / x) + D("1.95") * eu(neg(x) / 2) / x
    err = D("1.95") * eu(neg(x) / 2)
    L = sub(mul(sub(1, err), ll(div(low(b), high(a)))), err * 2 / x)
    qhi = floor(H * eu(y))
    return max(0, dd(L)), ud(H), qhi, ud(H * eu(neg(x)))


@cache
def segment(a, b):
    assert a < b
    if a < 16 < b:
        return tuple(x + y for x, y in zip(block(a, 16), block(16, b)))
    return block(a, b)


@cache
def Vbounds(a):
    # V(x) within two integer multiples of 1/UNIT
    if a <= 16:
        left = right = UNIT
        for q in base()[: index(a)]:
            left -= up(left, q)
            right -= right // q
        return left, right
    L, U = Vbounds(16)
    l, h, _, _ = block(R(16), a)
    return dd(mul(div(L, V), el(neg(D(h) / V / sub(1, eu(-16)))))), ud(
        D(U) / V * eu(neg(div(l, V)))
    )


class Counts:
    def __init__(self, m=FILT, max_cut=25):
        # Positive, negative errors for an interval-layer weight of height <=1.
        self.m = m
        upper = [ud(eu(neg(div(i, m)))) for i in range(146 * m + 1)]
        lower = upper[:]
        self.err = {}
        for j in range(1, m * max_cut + 1):
            a, b = R(j - 1, m), R(j, m)
            r = block(a, b)[1]
            if r:
                # We need V before the current block. Rounding the cutoff down
                # to an integer is enough for the clipping bound.
                cap = Vbounds(R(min(floor(a), 16)))[1]
                for i in range(len(upper)):
                    t = lower[i - j] if i >= j else cap
                    lower[i] = min(cap, lower[i] + up(r * upper[max(0, i - j)], UNIT))
                    upper[i] = min(UNIT, upper[i] + up(r * t, UNIT))
            if b in BANDS:
                self.err[b] = upper[:], lower[:]

    def errors(self, u, y):
        i = floor(mul(y, self.m))
        assert 0 <= i < len(self.err[u][0])
        return D(self.err[u][0][i]) / V, D(self.err[u][1][i]) / V

    def density(self, u, y):
        p, n = self.errors(u, y)
        a, b = Vbounds(u)
        return max(D(0), sub(div(a, V), n)), D(b) / V + p

    def strata(self, u, v, y, width, cap=8):
        # Lower bounds on weighted normalized populations j=0..cap.
        H = div(segment(u, v)[0], V)
        z = div(Vbounds(v)[0], V)
        fac = D(1)
        rows = []
        assert 0 < width <= 1
        for j in range(cap + 1):
            Y = sub(y, high(j * v))
            if Y < 0:
                break
            e = self.errors(v, Y)[1]
            amount = max(D(0), sub(mul(width, z), e))
            rows.append(mul(amount, fac))
            fac = div(mul(fac, H), j + 1)
        return rows


class Selberg:
    def __init__(self, m=CELLS, max_cut=23, last=MXL):
        self.m = m
        self.limit = m * last
        self.lower = {}
        self.upper = {}
        n = self.limit
        G = [UNIT] + [0] * n
        C = [1] + [0] * n
        for j in range(1, m * max_cut + 1):
            a = R(j - 1, m)
            b = R(j, m)
            if j <= 16 * m:
                primes = base()[index(a) : index(b)]
                count = len(primes)
                if count:
                    mass = sum(UNIT // (p - 1) for p in primes)
                    peak = up(UNIT, primes[0] - 1)
            else:
                mass, _, count, _ = block(a, b)
                peak = ud(1 / sub(el(low(a)), 1))
            if count:
                assert j >= 2
                self.update(G, j, mass, peak)
                self.plus(C, j - 1, count)
            if b in BANDS:
                self.lower[b] = list(accumulate(G))
                self.upper[b] = list(accumulate(C))

    def update(self, G, j, mass, peak):
        # Lower coefficients after adjoining a complete bin, at rounded-up log.
        n = self.limit
        coeff = UNIT
        tmp = G.copy()
        k = 0
        while mass > 0 and (k + 1) * j <= n:
            k += 1
            coeff = coeff * mass // (k * UNIT)
            if not coeff:
                break
            delta = j * k
            for i in range(delta, n + 1):
                G[i] += tmp[i - delta] * coeff // UNIT
            mass -= peak

    def plus(self, C, j, count):
        n = self.limit
        T = C.copy()
        for k in range(1, min(count, n // j) + 1):
            coef = comb(count, k)
            delta = k * j
            for i in range(delta, n + 1):
                C[i] += T[i - delta] * coef

    def bounds(self, u, k):
        assert 0 <= k * self.m <= self.limit
        g = self.lower[u][floor(k * self.m)]
        c = self.upper[u][floor(k * self.m)]
        assert g >= UNIT and c >= 1
        return D(g) / V, c


def build(path, m=CELLS):
    p = Counts()
    print("Counts", len(base()), len(p.err), p.m, flush=True)
    s = Selberg(m)
    print("Selberg", len(s.lower), m, s.limit, flush=True)
    d = {
        "counts": {"m": p.m, "rows": {str(k): v for k, v in p.err.items()}},
        "smooth": {
            "m": s.m,
            "limit": s.limit,
            "lo": {str(k): v for k, v in s.lower.items()},
            "hi": {str(k): v for k, v in s.upper.items()},
        },
    }
    if path:
        path.write_text(json.dumps(d, separators=(",", ":")))
    return p, s
