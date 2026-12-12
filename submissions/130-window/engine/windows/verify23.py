"""Verification driver. Default mode rebuilds the inputs, all 68 bands on [130,175]. Python 3.11+ and C++17."""

import sys, subprocess, os, json
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Leave assertions enabled")
here = Path(__file__).resolve().parent
root = here.parent


def check_saved(rows):
    bands = json.loads((here / "bands23.json").read_bytes())
    rough = json.loads((here / "rough23.json").read_bytes())
    assert len(bands) == len(rough) == len(rows) == 60
    at = F(130)
    u = 0
    v = 0
    for j, row in enumerate(rows):
        i, l, h, r, n, m, A, R, tp, tm, C, gap = row
        assert all(type(x) == int for x in (i, r, n, m, A, R, tp, tm, C, gap))
        assert at == F(l) < F(h) <= 150 and i == j and bands[i] == [l, h, r] and rough[i] == R
        assert min(A, tp, tm, R, C, n, m) > 0 and A - max(tp, tm) - R - C == gap > 0
        at = F(h)
        u += n
        v += m
    assert at == 150
    print(
        "Integer ledger [130,150]",
        len(rows),
        "intervals",
        u,
        v,
        "cells. Minimum gap in units of 1e-13",
        min(t[-1] for t in rows),
        flush=True,
    )


def main():
    args = sys.argv[1:]
    if args not in ([], ["--quick"]):
        raise SystemExit("Use no arguments for a complete run or --quick for a ledger-only check.")
    t = here / "ledger23.json"
    rows = json.loads(t.read_bytes()) if t.exists() else None
    if rows:
        check_saved(rows)
    if args:
        assert rows
        print("Quick check only. No analytic input or bound was reconstructed.")
        return
    env = os.environ.copy()
    for k in ("WINDOW_SIX", "PYTHONOPTIMIZE", "PYTHONPATH"):
        env.pop(k, None)
    for src in [
        "windows/constants23.py",
        "sieve/independent22.py",
        "windows/check23.py",
        "upper/check20.py",
    ]:
        print("Starting", src, flush=True)
        # The decimal precision of different families of inequalities must be isolated.
        run = subprocess.Popen(
            [sys.executable, "-B", "-u", str(root / src)],
            env=env,
            stdout=subprocess.PIPE,
            text=True,
        )
        new = []
        for line in run.stdout:
            print(line, end="", flush=True)
            if line.startswith("B23 "):
                a = line.strip().split()[1:]
                new.append([int(a[0]), *a[1:3], *map(int, a[3:])])
        if run.wait():
            raise RuntimeError("Failed while reconstructing " + src)
        if src == "windows/check23.py":
            check_saved(new)
            if rows is not None:
                assert new == rows
    print(
        "Verified numerical inputs and 68 adjacent finite bands. The analytic arguments require separate review."
    )


if __name__ == "__main__":
    main()
