"""Uniform proof of terminal bounds, on the actual log intervals.

Rebuild the sieve polynomials from individual supports, replace the harmonic
power convolutions by a delayed integral inequality, and optimize over a
finite set of valid bounds. The estimate (W2) uses only joint correlations.
"""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "upper"))
import number20 as ar
from number20 import D, R, low, high, add, sub, mul, div, neg, lu, ll, eu, el, rt
import expand21 as ep
from expand21 import proof, read
from math import prod, ceil, floor, sqrt, log
from functools import cache

S = 10**13
FUNIT = 10**20
FSTEP = 65536


def ceiling(a, b):
    return (a + b - 1) // b


@cache
def buchstab():
    """F(s)=1+int_1^s a F(t-1) dt/t; s>=0 and F(s)=1 up through 1."""
    n = FSTEP
    values = [FUNIT] * (n + 1)
    for j in range(n, 6 * n):
        values.append(values[j] + ceiling(100009 * values[j + 1 - n], 100000 * j))
    assert max(values) < 6 * FUNIT
    return values


class Window:
    def __init__(self, wide, n=32):
        self.wide = wide
        if wide:
            h, H = ll(6), lu(6)
            d = low(R(5, 6))
            fn = D("5.39")
            assert H < D("1.792")
        else:
            h, H = div(ll(32), 3), lu(32) / 3
            d = sub(1, eu(neg(h)))
            fn = D(4)
            assert H < D("1.156")
        self.h = h
        self.H = H
        self.d = d
        self.fn = fn
        self.pk = (D(1), H / d, (H / d) ** 2)
        assert 13 <= n <= 128 and not n % 2
        rows = []
        for k in range(n * 4):
            a = div(mul(h, k), n)
            b = H * (k + 1) / n
            degree = 1 if k < n else 0 if k < 3 * n else -1
            # Exact at t=k log(base)/n, bounding W by its integer index.
            j = min(k, n, 4 * n - k)
            i = j + degree
            assert i >= 0
            l = mul(el(neg(H * k / n)), 1)
            r = eu(neg(a))
            L = el(neg(b))
            Rr = eu(neg(div(mul(h, k + 1), n)))
            assert l <= r and L <= Rr
            j0 = div(mul(h, j), n)
            j1 = H * j / n
            i0 = div(mul(h, i), n)
            i1 = H * i / n
            A, B = sub(l, Rr), r - L
            assert 0 < A <= B
            axis = [B]
            for m in (1, 2):
                down = sub(mul(l, ar.powlo(j0, m)), Rr * i1**m)
                hi = r * j1**m - mul(L, ar.powlo(i0, m))
                if degree == 1:
                    A, B = add(down, mul(m, A)), hi + m * B
                elif degree == 0:
                    A, B = down, hi
                else:
                    A, B = sub(down, m * B), hi - mul(m, A)
                assert 0 < A <= B
                axis.append(B / ar.powlo(d, m))
            rows.append((a, b, *axis))
        self.parts = rows
        self.I = sum(r[-1] for r in rows)
        if wide:
            assert D("1.52") < self.I < D("1.53")
        else:
            grad = (eu(H) - 1 + eu(4 * H) - el(mul(3, h))) / ar.powlo(d, 2)
            assert grad > 1 and self.I < D("1.31") and self.I * grad * (1 + D("1e-10")) ** 4 < 4**4

    def population(self, z, Z, u, v, eta):
        y = sub(z, v)
        Y = Z - u
        assert y > 80 and 20 <= u < v <= D("46") and Y < 7 * u
        # A single global atom and density for all admissible prime variables.
        cu = FSTEP / div(u, 1)
        vals = buchstab()
        scale = D(FUNIT) * D(".999991")
        peak = vals[ceil((Y - u) * cu)] / scale
        e0 = 1 / sub(el(u), 1) + peak * 2 * eta / sub(y, 4 * self.H)
        p0, p1, p2 = [e0 * t for t in self.pk]
        for a, b, x0, x1, x2 in self.parts:
            n = ceil((Y - u - a) * cu)
            assert 0 <= n <= 6 * FSTEP
            coef = vals[n] / mul(scale, sub(y, b))
            p0 += coef * x0
            p1 += coef * x1
            p2 += coef * x2
        return p0, p1, p2


@cache
def shapes():
    # Autocorrelations of boxes of width 1/2 with piecewise constant
    # nonnegative heights. Adjacent dot product normalizes at +/-1/2.
    rows = set()
    for n in [
        *range(2, 25),
        28,
        32,
        36,
        40,
        44,
        48,
        56,
        64,
        72,
        80,
        96,
        120,
        144,
        180,
        256,
        384,
        512,
        800,
        1024,
        1600,
        2048,
    ]:
        for k in (0, 1, 2):
            a = [((j + 1) * (n - j)) ** k for j in range(n)]
            den = sum(x * y for x, y in zip(a, a[1:]))
            value = sum(j * j for j in a)
            assert den <= value <= 2 * den
            rows.add((high(R(sum(a) ** 2, 2 * den)) + D("1e-9"), high(R(value, den))))
    # Include the ordinary trapezoids.
    for i in range(-3, 13):
        t = high(R(2) ** i)
        rows.add((1 + t + D("1e-12"), rt(1 + 1 / t)))
    out = []
    for x, y in sorted(rows):
        if not out or y < out[-1][1]:
            out.append((x, y))
    return out


@cache
def proposals():
    return [(float(x), float(y)) for x, y in shapes()]


@cache
def soft():
    ans = []
    for T, K, N, tot, raw in read(proof / "soft19.json"):
        assert K == 188189692 and K < el(20) and lu(K) < 24
        G = R(T * raw, 10**12) - N
        H = R(T * T * (raw + N), 10**12) - 2 * T * N + tot
        assert G > 0 and H > 0 and T * N > tot
        ans.append((high(H / G**2), high((T * N - tot) / G), D(25 * K)))
    return ans


@cache
def floatsoft():
    return [(float(g), float(p)) for g, p, s in soft()]


def propose(a, b):
    # Small floating point optimization over the legal projection family.
    # a = I2/U2 ; b is the ratio of the linear term per unit angular mass
    # to the value at gamma=0. Input and proposed price are never trusted.
    low = 1
    idx = 0
    val = 0.0
    for k, (f, p) in enumerate(floatsoft()):
        w = a * f
        y = p * b
        if y >= 1:
            continue
        t = min(0.5, (1 - y * sqrt(max(0, (w - 1) / (w - y * y)))) / w) if w > 1 else 0.5
        now = sqrt(max(0, 1 - 2 * t + w * t * t)) + y * t
        if now < low:
            idx = k
            val = t
            low = now
    return idx, round(4096 * val)


def shapesel(x, z):
    # A float proposal only. Re-evaluate the selected bound with directed rounding.
    a, c = float(x), float(z)
    return min((f * a + 3 * h * c, i) for i, (f, h) in enumerate(proposals()))[1]


def eta(u):
    if u < 25:
        return max(D("7.437e-6"), D("1.95") * eu(neg(u) / 2))
    if u < 30:
        return D("7.437e-6")
    if u < 35:
        return D("6.076e-7")
    return D("4.977e-8")


def segment(l, h, win, rows, choices, start, end):
    # Use exact rational endpoints for checking coverage. All arithmetic
    # below uses lower or upper directed decimals for those endpoints.
    X = D("1e-10")
    a = low(l)
    b = high(h)
    z = sub(sub(a, lu(a - 1)), X)
    Z = b - ll(b - 1) - X
    assert z > 125 and Z < 146 and z < Z
    rho = (a - 1) * eu(X - a / 2)
    at = R(start)
    price = 0
    for lq, hq, _, n, i, *ignore in rows:
        assert at == R(lq) < R(hq) <= at + R(1, 4) and type(n) == int and n >= 1
        at = R(hq)
        u = low(lq)
        v = high(hq)
        assert 20 <= u < v <= D("46")
        w = (v - u) / n
        dw = div(sub(low(hq), high(lq)), n)
        e = eta(u)
        assert 0 < dw <= w <= D(".251") and e <= D(".00009")
        p0, p1, p2 = win.population(z, Z, u, v, e)
        logp = lu(v / u)
        H = (1 + e) * logp + 2 * e / u
        if v <= D("43.74"):
            assert eu(v) < 10**19
            H = min(H, logp + D("1.95") * eu(neg(u) / 2) / u)
        c = eu(w) * H / n
        t = v - dw
        mu, V, M = choices[i]
        off = M * M * c * c * eu(t) * rho
        diag = c * eu(neg(u))
        shape = shapesel(V * diag, off)
        f, j = shapes()[shape]
        assert 0 < f < 4100 and 1 <= j < 4 and 10000 * eu(neg(u)) < 1
        inside = rt(f * V * diag + 3 * j * off)
        ef = eu(neg(dw) / 2)
        add = 2 * win.fn * M * c * eu(t) * rho
        index, k = propose(float(win.I / p2), float(add / (inside * rt(ef * p2))))
        assert 0 <= k <= 2048 and 0 <= index < len(soft())
        g = D(k) / 4096
        G, ar0, S0 = soft()[index]
        den = win.I * G + win.pk[2] * S0**2 * eu(v - z)
        co = rt(ef * ((1 - 2 * g) * p2 + g * g * den))
        shift = w * rt(2 * p0) / mul(2, win.d)
        charge = 2 * Z * (H * p1 * mu + n * ((co + shift) * inside + add * g * ar0))
        price += ceil(charge * S)
    assert at == end
    return price
