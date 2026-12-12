"""Complete independent lower-range arithmetic bound. No prior prices enter any summand."""

from price22 import *
import tree22, starts22, subprocess
from tempfile import TemporaryDirectory

sys.path.insert(0, str(ROOT / "terminal"))
import terminal21 as w

sys.path.insert(0, str(ROOT / "common"))
import start19, window19


def bases():
    assert window19.bound() < R("5.39")
    start19.inputs()
    with TemporaryDirectory() as td:
        exe = Path(td) / "start"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", str(ROOT / "common/start19.cpp"), "-o", str(exe)],
            check=True,
        )
        bound = start19.run(exe, 288)
    return [(R(130), R(131), 34, bound)] + starts22.main()


@cache
def choices(r):
    assert 34 <= r <= 38
    data = json.loads((ROOT / "terminal/routes21.json").read_bytes())[str(min(r, 36))]
    return {
        int(i): tuple(high(R(z, w.ep.DEN)) for z in w.ep.exact(r, m, k)[0])
        for i, (m, k, *_) in data.items()
    }


def rows():
    d = ROOT / "windows"
    bands = json.loads((d / "bands23.json").read_bytes())
    reference = json.loads((d / "rough23.json").read_bytes())
    assert len(bands) == len(reference) == 60
    return [dict(lo=a, hi=b, rank=r, R=x) for (a, b, r), x in zip(bands, reference)]


def cutoff(h):
    return 326 if h <= 131 else 337 if h <= 134 else 375 if h <= 140 else 376


def target(h):
    x = high(h)
    assert x == h
    n = ceil((x - ll(x - 1) - D("1e-10")) * 10**22)
    assert n == ceil(mul(sub(sub(x, lu(x - 1)), D("1e-10")), 10**22))
    return R(cutoff(h) * n, 1200 * 10**22)


def assemble(seed, inp, possible):
    plans = json.loads((ROOT / "sieve/choices22.json").read_bytes())
    count = 0
    entries = []
    at = R(130)
    win = [Window(False), Window(True)]
    wt = [w.Window(False), w.Window(True)]
    for i, t in enumerate(rows()):
        l, h, r = R(t["lo"]), R(t["hi"]), t["rank"]
        assert at == l < h <= 150
        at = h
        wide = h <= 131
        fixed = next(f for a, b, j, f in seed if a <= l < h <= b and r == j)
        interval = Interval(l, h, r, win[wide], inp)
        end, direct, parts = interval.price(possible)
        assert end == 20 and len(parts) == 4
        # Direct edges include all repeats. Use a single elementary
        # bound 1/(exp(20)-1) on the sum of squares above 20.
        reserve = ceil(10**13 * (2 * interval.Z * (1 / interval.g - 1) / sub(el(20), 1)))
        stop = target(h)
        strips = []
        x = R(20)
        for k, j in plans[str(i)]:
            assert type(k) == type(j) == int and k >= 1 and x < stop
            m = 8 if x < 21 else 16 if x < 23 else 64 if wide else 32
            y = min(stop, x + R(1, m))
            strips.append((x, y, None, k, j))
            x = y
        assert x == stop
        n = len(strips)
        count += n
        E = w.segment(l, h, wt[wide], strips, choices(r), 20, stop)
        total = fixed + direct + E + reserve
        print("R22", i, l, h, r, n, fixed, *parts, E, reserve, total, flush=True)
        assert total == t["R"] and type(t["R"]) == int, (i, total, t["R"])
        entries.append((l, h, r, fixed, *parts, E, reserve, total))
    assert count == 36431 and at == 150
    print("R22 matched", len(entries), "slabs", count, "groups", flush=True)
    return entries


def check():
    assert __debug__
    seed = bases()
    inp = Inputs(*build(None), tree22.make_all())
    return assemble(seed, inp, example())


if __name__ == "__main__":
    check()
