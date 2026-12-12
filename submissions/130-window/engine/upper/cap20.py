"""Uniform (L3) bound used in the auxiliary comparison on [150,168]."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import linecode as lc
from arithmetic import F, eu, ll, lu, ru, ceil, floor, cut, cache

B = lc.BASE


@cache
def settings():
    assert lc.det() == 65 and F(1, 3) > lc.alpha and F(2, 3) < lc.span
    assert 2 * 168 + 40 < 3 * 126
    assert 64 * lc.span * ru(1 / lc.alpha) * eu(F(126, 130)) / 11 < 19
    assert lu(1 + lc.span) < F(".53") and lu((1 + lc.alpha) ** 2 / (4 * lc.alpha)) < F(".34")
    return [(k, j, c, d) for k, j, c, d in lc.cases()]


def one(a, b, l, h):
    k0 = (150 - b) / 3
    k1 = (168 - a) / 3
    Y = floor(2 * (a - h + ll(lc.span)))
    cap = ceil(65 + 19 * eu((b + h) / 2))
    count = ceil((lc.span * eu(-l) + eu(-a)) * B)
    fallback = ceil(
        65 * count
        + 19 * B * max(lc.span * eu(t / 2) + eu(-t / 2) for t in (max(a - h, F("-.53")), b - l))
    )
    if fallback <= 50 * B:
        return fallback
    ops = []
    for k, j, c, d in settings():
        th = (j - 1) << k
        if th >= cap:
            continue
        mass = floor(2 * (c * (2 * (k0 - h) + d) - lu(4)))
        z = ceil(2 * ((4 - 2 * c) * k1 + 2 * b + (2 * c - 2) * h + F(".34") - c * d) / k)
        if mass < 1 or z > 80 or z > Y + 7:
            continue
        freq = lc.event(mass, z, Y)
        ops.append((th, ceil(lc.span * eu(-l) * freq)))
    last = count
    acc = 0
    for th, num in sorted(ops):
        if num < last:
            acc += th * (last - num)
            last = num
    return min(fallback, acc + last * cap)


def run():
    settings()
    data = []
    for i in range(10, 40):
        a, b = F(i), F(i + 1)
        peak = 0
        for j in range(i + 2):
            l, h = F(j), F(j + 1)
            u = one(a, b, l, h)
            if u > 128 * B:
                u = min(
                    u,
                    max(
                        one(a + F(x, 2), a + F(x + 1, 2), l + F(y, 2), l + F(y + 1, 2))
                        for x in range(2)
                        for y in range(2)
                    ),
                )
            peak = max(peak, u)
        data.append((peak + B - 1) // B)

    print("Uniform cap", max(data), data)
    assert max(data) <= 203
    return max(data)


if __name__ == "__main__":
    run()
