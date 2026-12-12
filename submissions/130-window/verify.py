"""Check the tables and reconstruct the moving-window bounds on [130,175]."""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
from fractions import Fraction as F
from functools import cache
from math import ceil, isqrt, prod, comb, floor
from pathlib import Path
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Use Python without -O or -OO. The proof checks require assertions.")
if sys.version_info < (3, 11):
    raise RuntimeError("Use Python 3.11 or newer.")

HERE = Path(__file__).resolve().parent
ENGINE = HERE / "engine"
PRECISIONS = (
    ("upper/number20.py", 44, 78, 2),
    ("common/direct19.py", 52, 84, 2),
    ("common/arithmetic.py", 68, 86, 1),
)


def interval_rows(chapter, width):
    """Only accept a numeric row with an explicit pair of rational endpoints."""
    rows = []
    for line in chapter.splitlines():
        line = line.replace("$", "")
        if not re.match(r"^\| \[\d", line):
            continue
        end, *cells = line.strip("| ").split("|")
        a, b = end.strip().strip("[]").split(",")
        row = [F(v.strip()) for v in [a, b, *cells]]
        if len(row) == width:
            rows.append(row)
    return rows


def upper_exp(h):
    """Upper bound exp(h) without the decimal library used by the engine."""
    assert 0 < h <= 175
    x = h / F(256)
    v = value = F(1)
    for i in range(1, 23):
        v *= x / i
        value += v
    # Starting with the first omitted term, successive ratios are at most x/24.
    value += v * x / 23 / (1 - x / 24)
    scale = 10**45
    u = ceil(value * scale)
    for _ in range(8):
        u = (u * u + scale - 1) // scale
    return F(u, scale)


SCALE = 10**38


@cache
def _log_box(x):
    """For 1 <= x <= 2 use log(x)=2 atanh(t) with 0 <= t <= 1/3."""
    assert 1 <= x <= 2
    t = (x - F(1)) / (x + 1)
    v = t
    s = 0
    for i in range(42):
        s += 2 * v / (2 * i + 1)
        v *= t * t
    r = 2 * v / (85 * (1 - t * t))
    return F(floor(s * SCALE), SCALE), F(ceil((s + r) * SCALE), SCALE)


def _log(x):
    x = F(x)
    k = 0
    while x > 2:
        k += 1
        x /= 2
    a, b = _log_box(x)
    l, h = _log_box(2)
    return a + k * l, b + k * h


def _moments(h, y):
    v = [1 - y]
    for j in range(1, 5):
        v.append(j * v[-1] - h**j * y)
    assert min(v) > 0
    return v


def main_term(a, b):
    """Use upper endpoints for h and exp(-h) in the moment subtraction."""
    high_range = a >= 150
    if high_range:
        z = a - _log(a * F("1.000001"))[1]
        Z = b - _log(b * F("1.000001"))[0]
        H = _log(3)[1]
        W = W0 = F(1, 3)
        n, d, resolution = 1, 360, 10**10
    else:
        unit = 10**22
        z = F(floor((a - _log(a - 1)[1] - F("1e-10")) * unit), unit)
        Z = F(ceil((b - _log(b - 1)[0] - F("1e-10")) * unit), unit)
        if b <= 131:
            H = _log(6)[1]
            W = W0 = F(1, 6)
        else:
            H = _log(32)[1] / 3
            W0 = F("0.31498026247371829119180265181955708764")
            W = W0 + F(1, SCALE)
            assert W0**3 < F(1, 32) < W**3
        n, d, resolution = (
            4,
            (326 if b <= 131 else 337 if b <= 134 else 375 if b <= 140 else 376),
            10**13,
        )
    assert z - 4 * H > 35 and 4 * d > 1200 and d * Z / 1200 < z - 4 * H
    if b <= 134:
        assert 2 * Z / 3 < z - 4 * H
    x, y = _moments(H, W), _moments(3 * H, W**3)
    s = sum(sum(comb(j, k) * x[k] * y[j - k] for k in range(j + 1)) / Z**j for j in range(n + 1))
    lower = 2 * s / (1 - W0) - 4 * F("4.977e-8") * Z / (z - 4 * H)
    return floor(resolution * lower)


def check_ranks(pairs):
    primes = [p for p in range(2, 250) if all(p % d for d in range(2, isqrt(p) + 1))]
    for h, r in pairs:
        assert r.denominator == 1 and 34 <= r <= 43, (h, r)
        assert prod(primes[: int(r) + 1]) > upper_exp(h), ("rank", h, r)
    g = prod(F(p - 1, p) for p in primes[:34])
    assert ceil(F(253 * 8, 35000) * (2454994715530047 - 273068848938134 / g)) == 172643055702


def coverage(rows, lo, hi):
    point = F(lo)
    for a, b, *_ in rows:
        assert point == a < b <= hi, ("coverage", point, a, b, hi)
        point = b
    assert point == hi, ("endpoint", point, hi)


def read_json(name):
    return json.loads((ENGINE / "windows" / name).read_bytes())


def verify_tables():
    text = (HERE / "proof.md").read_text(encoding="utf8")
    chapters = re.split(r"^## (\d+)\. ", text, flags=re.M)
    assert list(map(int, chapters[1::2])) == list(range(1, 14))
    sec = [""] + chapters[2::2]
    lower = interval_rows(sec[11], 11)
    upper = interval_rows(sec[12], 13)
    cuts = interval_rows(sec[4], 6)
    seeds = interval_rows(sec[12], 8)
    assert (len(lower), len(upper), len(cuts), len(seeds)) == (60, 8, 6, 3)
    coverage(lower, 130, 150)
    coverage(upper, 150, 175)
    coverage(cuts, 131, 150)
    coverage(seeds, 150, 175)
    check_ranks([(r[1], r[2]) for r in lower + cuts + seeds] + [(r[1], r[4]) for r in upper])
    with (HERE / "components.tsv").open(encoding="ascii", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        assert (
            next(reader)
            == "i l h rank groups seed edge1 edge2 edge3 edge4 terminal repeat R".split()
        )
        parts = [[F(n) for n in row] for row in reader]
    saved = read_json("ledger23.json")
    bands = read_json("bands23.json")
    rough = read_json("rough23.json")
    for i, (r, part, row, band, total) in enumerate(
        zip(lower, parts, saved, bands, rough, strict=True)
    ):
        a, b, rank, n, m, A, R, tp, tm, C, margin = r
        assert len(part) == 13 and part[:4] == [i, a, b, rank]
        assert [i, *r] == list(map(F, row)) and row[1:4] == band
        assert all(type(k) is int for k in (row[0], *row[3:], total))
        assert all(k.denominator == 1 and k > 0 for k in part[4:])
        assert min(A, R, tp, tm, C, n, m) > 0
        assert sum(part[5:-1]) == part[-1] == R == total, ("sieve", i)
        assert A - R - max(tp, tm) - C == margin > 0, ("margin", i)
        if b <= 131:
            assert part[5] == 172643055702 and rank == 34
        else:
            (cut,) = [s for s in cuts if s[0] <= a < b <= s[1]]
            assert part[5] == cut[-1] and rank == cut[2]
    assert sum(t[4] for t in parts) == 36431
    assert sum(t[3] for t in lower) == 99811 and sum(t[4] for t in lower) == 51532
    for a, b, d, mesh, rank, n, A, S, E, F0, T, C, margin in upper:
        (seed,) = [s for s in seeds if s[0] <= a < b <= s[1]]
        assert d == 360 and seed[2] >= rank and min(mesh, n, A, S, E, F0, T, C) > 0
        assert all(q.denominator == 1 for q in (rank, n, A, S, E, F0, T, C, margin))
        assert A - S - E - F0 - T - C == margin > 0, ("upper", a)
    for r in lower + upper:
        a, b = r[:2]
        assert main_term(a, b) == (r[5] if b <= 150 else r[6]), ("main term", a, b)
    print("All 68 prime main terms matched by rational recomputation.", flush=True)
    assert min(r[-1] for r in lower) == 39273679669
    assert min(r[-1] for r in upper) == 739403937
    summary = re.findall(
        r"^\| \$(\d+)\\le L\\le(\d+)\$ \| \$\[([\d.]+),([\d.]+)\]\$ \| \$([\d.]+)\$ \|$",
        sec[1],
        re.M,
    )
    assert len(summary) == 5
    start = 130
    for row in summary:
        left, right, x, y, gap = map(F, row)
        assert start == left < right
        start = right
        rows, unit = (lower, 10**13) if right <= 150 else (upper, 10**10)
        subset = [r for r in rows if left <= r[0] < r[1] <= right]
        coverage(subset, left, right)
        least = min(subset, key=lambda r: r[-1])
        assert least[:2] == [x, y] and gap * unit == least[-1]
    assert start == 175
    print("Tables: 60 adjacent intervals on [130,150] and 8 on [150,175].", flush=True)
    print("Minimum margins: 39273679669/10^13 and 739403937/10^10.", flush=True)
    return lower, parts, cuts, upper, seeds


def match_rows(lines, tables):
    lower, parts, cuts, upper, seeds = tables

    def records(prefix):
        return [
            list(map(F, s.split()[1:]))
            for s in lines
            if s.startswith(prefix + " ") and s.split()[1][0].isdigit()
        ]

    assert records("R22") == parts
    assert records("B23") == [[i, *r] for i, r in enumerate(lower)]
    assert cuts == [r[:3] + r[4:] for r in records("S22")]
    assert seeds == [r[:-1] for r in records("SEED")]
    (first,) = [s for s in lines if s.startswith("S19 ")]
    assert first.split()[-3:] == ["2454994715530047", "273068848938134", "172643055702"]
    assert "UNIT 10000000000" in lines
    live = [
        list(map(F, s.split())) for s in lines if re.fullmatch(r"\d+ \d+ \d+ [\d.]+(?: \d+){9}", s)
    ]
    assert live == upper


def rebuild(precision):
    if not shutil.which("c++"):
        raise RuntimeError("Full reconstruction requires a C++17 compiler named c++ with __int128.")
    env = os.environ.copy()
    for var in ("PYTHONPATH", "PYTHONOPTIMIZE", "PYTHONSAFEPATH", "WINDOW_SIX"):
        env.pop(var, None)
    with TemporaryDirectory(prefix="window-check-") as temp:
        dest = Path(temp) / "engine"
        shutil.copytree(ENGINE, dest, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        if precision:
            for name, base, extra, n in PRECISIONS:
                f = dest / name
                s = f.read_text(encoding="utf8")
                assert s.count(f"prec={base}") == n
                f.write_text(s.replace(f"prec={base}", f"prec={extra}"), encoding="utf8")
        lines = []
        with subprocess.Popen(
            [sys.executable, "-B", "-u", str(dest / "windows/verify23.py")],
            cwd=temp,
            env=env,
            stdout=subprocess.PIPE,
            text=True,
        ) as proc:
            for line in proc.stdout:
                print(line, end="", flush=True)
                lines.append(line.strip())
            if proc.wait():
                raise RuntimeError("Reconstruction failed")
        return lines


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--quick",
        action="store_true",
        help="Check arithmetic, ranks, main terms and coverage without the full sieve and rectangle calculations",
    )
    mode.add_argument(
        "--precision", action="store_true", help="Rebuild using longer decimal significands"
    )
    args = parser.parse_args()
    tables = verify_tables()
    if args.quick:
        print("Quick check only. Sieve and rectangle bounds were not reconstructed.")
        return
    match_rows(rebuild(args.precision), tables)
    print("All 68 moving-window estimates matched. Analytic derivations require separate review.")


if __name__ == "__main__":
    main()
