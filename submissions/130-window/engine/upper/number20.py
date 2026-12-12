"""Directed scalar operations for the independent upper continuation."""

from decimal import Context, Decimal as D, ROUND_CEILING, ROUND_FLOOR, setcontext
from fractions import Fraction as R
from functools import cache
from math import prod, isqrt, floor, ceil, factorial as fac, comb
import sys

if not __debug__:
    raise RuntimeError("Do not disable assertions")
up = Context(prec=44, rounding=ROUND_CEILING)
dn = Context(prec=44, rounding=ROUND_FLOOR)
setcontext(up)
add, sub, mul, div, powlo = dn.add, dn.subtract, dn.multiply, dn.divide, dn.power


def low(a):
    f = R(a)
    return div(f.numerator, f.denominator)


def high(a):
    f = R(a)
    return D(f.numerator) / f.denominator


def eu(t):
    return D(t).exp().next_plus()


def el(t):
    return D(t).exp().next_minus()


def lu(t):
    return D(t).ln().next_plus()


def ll(t):
    return D(t).ln().next_minus()


def rt(t):
    assert t >= 0
    return D(t).sqrt().next_plus()


def sixth(t):
    assert t > 0
    return eu(lu(t) / 6)


def neg(t):
    return D(t).copy_negate()


def pg(t):
    return max(D(0), D(t))


@cache
def exm(t):
    return eu(-D(t))  # only for exact small integers


@cache
def ex(t):
    return eu(t)


def upint(x):
    return ceil(x * UNIT)


def valstr(x):
    return f"{x // UNIT}.{x % UNIT:010d}"


def sieve(n):
    v = bytearray([1]) * (n + 1)
    for j in range(2, isqrt(n) + 1):
        if v[j]:
            v[j * j :: j] = bytes(1 + (n - j * j) // j)
    return [j for j in range(2, n + 1) if v[j]]


ps = tuple(sieve(2500))


def rank(t):
    upper = eu(t)
    m = 1
    for k, q in enumerate(ps):
        m *= q
        if m > upper:
            return k
    raise ArithmeticError("Insufficient prime prefix")


@cache
def g(r):
    return prod((R(p - 1, p) for p in ps[:r]), start=R(1))


@cache
def plain(r):
    # Quadratic upper Bonferroni polynomial, possibly ignoring a final segment.
    ans = set()
    for h in range(1, min(12, r) + 1):
        den = g(h) / g(r)
        a = b = c = R(0)
        for k in range(h, min(r, 60) + 1):
            if a > 1:
                break
            mu = 1 - a + b
            one = (1 - a) * (k - h - a) + a - (a * a - 2 * b)
            M = den * ((1 << h) * (mu + one + c) - mu)
            assert den * mu >= 1 and M > 0
            ans.add((high(den * mu - 1), high(M)))
            t = R(1, ps[k])
            c += (k - h - a) * (1 - t)
            b += a * t
            a += t
    out = []
    for d, m in sorted(ans):
        if not out or m < out[-1][1]:
            out.append((d, m))
    return out


def tariff(menu, G):
    return min(d + m * G for d, m in menu)


eps = D("4.977e-8")
H = lu(3)
Hlo = ll(3)
D0 = low(R(2, 3))
V = high(R(2, 3))
W = high(R(26, 27))
W0 = low(R(26, 27))
K0 = D("1.000001")
UNIT = 10**10


class Band:
    def __init__(self, l, h, d):
        self.l = l = D(l)
        self.h = h = D(h)
        assert 150 <= l < h <= 175 and l == int(l) and h == int(h) and h <= D("1.35") * l
        assert d in range(335, 401)
        self.d = d
        self.rank = rank(h)
        self.z = z = sub(l, lu(K0 * l))
        self.Z0 = l - ll(K0 * l)
        self.Z = Z = h - ll(K0 * h)
        self.y = Z * d / 1200
        assert z > 144 and 4 * self.y > Z and self.y < z - 4 * H
        self.p = eu(l)
        self.p0 = el(l)
        self.menu = plain(self.rank)
        # Accumulate the lower bound for A with first-order Taylor term.
        t = div(sub(2, H), 3)
        u = div(sub(26, 3 * H), 27)
        # 2/D = 3
        main = add(low(R(52, 27)), div(mul(3, add(mul(t, W0), mul(u, D0))), Z))
        self.A = floor(mul(UNIT, sub(main, 4 * eps * Z / sub(z, 4 * H))))
        assert self.A > 1925 * UNIT // 1000

    def reserve(self, y):
        # Includes both (W3) and (21). Only the part above exp(y) is charged.
        return upint(3 * self.Z * H * high(1 / g(self.rank) - 1) / sub(el(y), 1))
