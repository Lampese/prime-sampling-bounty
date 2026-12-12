"""Rational shape factors for all sampling rectangles. The two axes here have
upper endpoints U and V. The log-width of the sampling axis is j*ln(32)/3."""

from arithmetic import *
from math import lcm

N = 1536
E = F(1, 10**15)


@cache
def logs(j):
    # Upper bounds on -log(t) at the left endpoints of the uniform cells.
    t = el(-j * hu)
    return [clip(-ll(t + (1 - t) * F(i, N)), 16) for i in range(N)]


def aperture(w, h, ell, a, b, i):
    def interval(width):
        x = F(i, N)

        def cum(t):
            if t < 0:
                return 1 - cum(-t)
            return 1 - max(0, 1 - t / w) ** 2 / 2

        return cum(x + width / 2) - cum(x - width / 2)

    return (a * interval(h) - b * interval(ell)) / h


def shape(seq):
    W, h, ratio, z, m, n, t = map(F, seq)
    assert (
        W in (2, 6)
        and 0 < h < 60
        and 0 < ratio < 1
        and -1 <= z <= 0
        and F(1, 20) <= m <= n <= 80
        and 0 <= t <= 1
    )
    W = int(W)
    phi = {2: 1, 6: 2}[W]
    pr = (2,) if W == 2 else (2, 3)
    ell = h * ratio
    # Exact mesh, so both centered base progressions have even lengths.
    K = 2 * lcm(*(q.denominator for q in (h, ell, m, n)))
    assert K <= 10**7
    b = z / (1 - ratio)
    a = 1 + b * ratio
    assert a > 0 and a - b <= 2 and a * h - b * ell == h

    def corr(j):
        T = lambda v: max(0, v - j)
        return (
            a * a * T(h) + b * b * T(ell) - 2 * a * b * (T((h + ell) / 2) - T((h - ell) / 2))
        ) / h**2

    R0 = corr(0)
    knots = ell, (h + ell) / 2, (h - ell) / 2, h
    R = max(j * R0 / (R0 - corr(j)) for j in knots)
    assert h <= R <= 200 and R > F(1, 10)
    for j in knots:
        assert corr(j) <= R0 * (1 - j / R)
    # The true displacement uses any real interpolation on the small grid.
    inv = []
    for i in range(1, N // 2 + 1):
        val = (1 - t) * aperture(m, h, ell, a, b, i) + t * aperture(n, h, ell, a, b, i)
        assert val > F(1, 1000)
        inv.append(clip(1 / (val - F("1e-12")), 16))
    assert inv == sorted(inv)
    inv = inv[::-1] + inv
    total = sum(inv)
    base = F(W) * R0
    top = (1 - t) / m + t / n
    mid = t * (1 - m / n) / n

    def power(k):
        return (
            2
            * (m * sum(top**q * mid ** (k - q) for q in range(k + 1)) + (n - m) * mid**k)
            / (k + 1)
        )

    def envelope(r):
        k = 2 * r
        factor = prod((2**k + (p - 1) * F(p - 2, p - 1) ** k) / p for p in pr)
        return (power(k) + top**k * F("1e-22")) * factor

    ans = {}
    for j in range(1, k + 1):
        wmin = 1 - eu(-j * hl)
        w = 1 - el(-j * hu)
        assert F(".68") < wmin <= w <= (1 if IS6 else F(".97"))
        # D is the least multiple of K >= span/W+8, with V>exp(67)
        assert (K + 9) * W < E * wmin * el(62)
        assert W / (wmin * el(62)) < F("1e-22")
        mult = F(phi, W) * w * (1 + E)
        i0 = w * total / N
        i1 = w * sum(x * v for x, v in zip(logs(j), inv)) / N
        err = 2 * EPS * total
        # F*k_count^2/V^2 <= ramp[0]/y + ramp[1]/(y*(y-width)) + ramp[2]/(y-width).
        ramp = [mult * i0, mult * i1, mult * err]
        omega = F(W, phi) * top / wmin
        si = F(W, phi) * (power(2) + top**2 * F("1e-22")) / wmin
        assert 0 < si < omega < 100 and base / wmin > F(1, 100)
        row = [
            base / wmin,
            R * w / W * (1 + E),
            *ramp,
            si,
            omega,
            envelope(2) / wmin**3,
            envelope(3) / wmin**5,
        ]
        ans[j] = list(map(lambda x: str(clip(x, 21)), row))
    return ans


def all_shapes():
    return [shape(s) for s in read(HERE / "shapes.json")]


if __name__ == "__main__":
    save(sys.argv[1], all_shapes())
