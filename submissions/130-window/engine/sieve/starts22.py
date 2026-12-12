"""Uniform single-function seed calculations above 131 via the S19 recurrence."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import subprocess
from math import prod, ceil, isqrt, floor
from fractions import Fraction as R
from functools import cache

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "upper"))
import number20 as ar
from number20 import el, eu, ll, lu, low, high, D, neg, sub, mul, div

U = 10**16
cuts = ["131", "131.647", "134", "136.664", "141.72", "146.81", "150"]


@cache
def grid(M):
    out = []
    for i in range(M):
        x = 10**24
        y = 2 * x
        v = pow(x, M) << i
        while x < y:
            b = (x + y) // 2
            if pow(b, M) >= v:
                y = b
            else:
                x = b + 1
        assert pow(x - 1, M) < v <= pow(x, M)
        out.append(x)
    return out


@cache
def prefix(M):
    assert 22026 < el(10) < eu(10) < 22027
    return tuple((p, (p**M - 1).bit_length()) for p in ar.sieve(22026))


def setup(a, b):
    assert 131 <= a < b <= 150
    assert R(1, 10) < ar.g(38)
    r = ar.rank(b)
    t = D("1e-10")
    X = div(el(sub(a, t)), a - 1)
    assert D("0.96874") * X < mul(low(R(31, 32)), X) - 2 and X > 10**54
    # Peak at most 1.70, Fourier norm <=4.
    h = lu(32) / 3
    assert h / sub(1, eu(neg(div(ll(32), 3)))) < D("1.70")
    assert D("1.31") * 160 * (1 + D(2) / 130) ** 2 < 4**4
    A = D("1.70") * (16 + high(R(8, 35))) / mul(mul(low(R(8, 35)), D("0.96874")), X)
    C = D(2) * 16 * 4 * (a - 1) * eu(t - a / 2) / D("0.96874")
    assert A < 1 and C < 1 and 34 <= r <= 38
    k = 2 * (b - ll(b - 1))
    return r, R(A), R(C), R(k)


def input_rows(r, M, ar0, c):
    m = grid(M)
    pr = prefix(M)
    nums = []
    sh = 0
    while True:
        i = len(nums)
        x = m[i % M] << (i // M)
        a = ceil(U * x * ar0 / (10**24))
        b = min(32 * U, ceil(U * x * c / (10**24)))
        if a > U:
            break
        if a + b <= U:
            assert i == sh
            sh += 1
        nums.append(f"{a} {b}")
    assert nums[-1].endswith(" " + str(32 * U))
    m = [f"{M} {len(nums)} {sh} {len(pr) - 4}", *nums]
    for j, (q, h) in enumerate([(1, 0), *pr[:r]]):
        z = ar.g(j) * U
        m.append(f"{q} {h} {floor(z)} {ceil(z)}")
    m.extend(f"{q} {s}" for q, s in pr[4:])
    return "\n".join(m) + "\n"


def run(td, a, b, M):
    r, A, C, k = setup(a, b)
    exe = td / f"rank{r}"
    if not exe.exists():
        src = (ROOT / "common/start19.cpp").read_text()
        assert src.count("constexpr int r=34;") == 1
        source = exe.with_suffix(".cpp")
        source.write_text(src.replace("constexpr int r=34;", f"constexpr int r={r};"))
        subprocess.run(["c++", "-std=c++17", "-O3", str(source), "-o", str(exe)], check=True)
    command = subprocess.run(
        [str(exe)], input=input_rows(r, M, A, C), text=True, check=True, capture_output=True
    )
    up, dn = map(int, command.stdout.split())
    price = ceil(10**13 * k * R(8, 35) * (up - dn / ar.g(r)) / U)
    assert price > 0
    print("S22", a, b, r, M, up, dn, price, flush=True)
    return price


def main(M=288):
    assert __debug__
    entries = []
    with TemporaryDirectory() as td:
        for a, b in zip(cuts, cuts[1:]):
            entries.append((R(a), R(b), ar.rank(D(b)), run(Path(td), D(a), D(b), M)))
    return entries


if __name__ == "__main__":
    main()
