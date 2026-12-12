"""Bounds are rational. Decimal elementary functions use nearest rounding followed by an outward step."""

from decimal import Context, Decimal
from fractions import Fraction as F
from math import isqrt, prod, ceil, floor
from functools import cache
from pathlib import Path
import os, sys, json

HERE = Path(__file__).resolve().parent
ctx = Context(prec=68)


def directed(x, t, up=True):
    a = F(x)
    y = ctx.divide(Decimal(a.numerator), Decimal(a.denominator))
    step = ctx.next_plus if up else ctx.next_minus
    y = step(y)
    op = getattr(ctx, t)
    return F(step(op(y)))


@cache
def el(x):
    return directed(x, "exp", False)


@cache
def eu(x):
    return directed(x, "exp", True)


@cache
def ll(x):
    return directed(x, "ln", False)


@cache
def lu(x):
    return directed(x, "ln", True)


def ru(x):
    return directed(x, "sqrt", True) if x else F(0)


def clip(x, j=22):
    return F(ceil(x * 10**j), 10**j)


def cut(x, j=22):
    return F(floor(x * 10**j), 10**j)


EPS = F(4977, 10**11)
EPSX = F(1, 10**10)
ANCH = F(130)
assert ANCH.denominator <= 1000 and 130 <= ANCH <= 140
P0 = floor(el(ANCH))
P1 = ceil(eu(ANCH))
assert 10**56 < P0 < P1 < 2 * P0


def zl(l):
    return cut(l - lu(l - 1) - EPSX)


def zu(l):
    return clip(l - ll(l - 1) - EPSX)


Z0 = zl(ANCH)
Z1 = zu(ANCH)
k = 3
IS6 = os.environ.get("WINDOW_SIX", "0") == "1"
HL6 = cut(ll(216) / 3)
HU6 = clip(lu(216) / 3)
hl = HL6 if IS6 else cut(ll(32) / k)
hu = HU6 if IS6 else clip(lu(32) / k)
THETA6 = F(6076, 10**10)
assert 125 < Z0 < Z1 < 136
D0 = 1 - eu(-hl)
D1 = 1 - el(-hu)


def dumps(d):
    return json.dumps(d, separators=(",", ":")) + "\n"


def save(path, data):
    Path(path).write_text(dumps(data))


def read(path):
    return json.loads(Path(path).read_bytes())


def one(s, b, a):
    assert s.count(b) == 1, (b, s.count(b))
    return s.replace(b, a)
