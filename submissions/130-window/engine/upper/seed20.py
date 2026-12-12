"""Uniform starting conditions of the complementary proof. No stored seed inputs."""

from pathlib import Path
from number20 import *
from tempfile import TemporaryDirectory
import subprocess

home = Path(__file__).resolve().parent
U = 10**16
seeds = [(150, 153, 32), (153, 160, 24), (160, 175, 16)]


@cache
def primes13():
    y = 442413
    assert y < el(13) < eu(13) < y + 1
    return sieve(y)[4:]


@cache
def meshgrid(M):
    points = []
    for i in range(M):
        lo = 10**24
        hi = lo * 2
        t = lo**M << i
        while lo < hi:
            x = (lo + hi) // 2
            if x**M >= t:
                hi = x
            else:
                lo = x + 1
        assert (lo - 1) ** M < t <= lo**M
        points.append(lo)
    return points


def trial(exe, l, h, M):
    a = R(U * 140 * l) / R(el(l))
    c = R(U * 140 * l) / R(el(D(l) / 2))
    amp = meshgrid(M)
    r = rank(h)
    assert 34 <= r <= 180 and g(r) > R(1, 16)
    rows = []
    i = 0
    j = 0
    while True:
        tau = R(amp[i % M] << (i // M), 10**24)
        x = ceil(a * tau)
        y = min(64 * U, ceil(c * tau))
        if x > U:
            break
        rows.append(f"{x} {y}")
        if x + y <= U:
            assert i == j
            j += 1
        i += 1
    assert rows[-1].endswith(" " + str(64 * U))
    shift = lambda q: (q**M - 1).bit_length()
    data = [f"{r} {M} {i} {j} {len(primes13())}", *rows]
    for k, q in enumerate((1,) + ps[:r]):
        data.append(f"{q} {shift(q)} {floor(g(k) * U)} {ceil(g(k) * U)}")
    for q in primes13():
        data.append(f"{q} {shift(q)}")
    proc = subprocess.run(
        [str(exe)], text=True, input="\n".join(data) + "\n", capture_output=True, check=True
    )
    x, y = map(int, proc.stdout.split())
    assert x >= y / g(r) > 0
    # A reusable bound for 2 delta_0 (x-y/g)/U, before multiplying by Z.
    a = R(16, 35) * (x - y / g(r)) / U
    print("SEED", l, h, r, M, i, j, x, y, upint(high(a) * h), flush=True)
    return a


def run():
    with TemporaryDirectory() as td:
        exe = Path(td) / "seed20"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", str(home / "seed20.cpp"), "-o", str(exe)], check=True
        )
        return {(l, h): trial(exe, l, h, M) for l, h, M in seeds}


if __name__ == "__main__":
    run()
