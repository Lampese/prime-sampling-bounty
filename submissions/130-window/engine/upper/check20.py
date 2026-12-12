"""Complementary high range proof. The only data read are these source files."""

from number20 import *
import rect20, rough20, seed20

areas = [
    (150, 151, 360, ".06"),
    (151, 153, 360, ".06"),
    (153, 156, 360, ".07"),
    (156, 160, 360, ".08"),
    (160, 164, 360, ".09"),
    (164, 168, 360, ".10"),
    (168, 174, 360, ".10"),
    (174, 175, 360, ".12"),
]


def run(data, factor=1):
    at = 150
    weak = UNIT * 10
    out = []
    print("UNIT", UNIT)
    print("lo hi d1200 mesh rank transfers A seed transitions reserve T C gap")
    for a, h, d, s in areas:
        assert at == a < h
        at = h
        b = Band(a, h, d)
        w = D(s) / factor
        (x,) = [v for (u, y), v in data.items() if u <= a and y >= h]
        start = upint(high(x) * b.Z)
        tr, n = rough20.Rcost(b)
        res = b.reserve(13)
        t = rect20.Tcost(b, w)
        c = rect20.Ccost(b, w)
        price = b.A - start - tr - res - t - c
        out.append((a, h, d, w, b.rank, n, b.A, start, tr, res, t, c, price))
        print(*out[-1], flush=True)
        weak = min(weak, price)
    print("MIN", weak, "at", min(out, key=lambda r: r[-1])[:2])
    assert at == 175 and weak > 0
    return out


if __name__ == "__main__":
    import cap20

    cap20.run()
    import spline14

    assert spline14.verify()
    starts = seed20.run()
    run(starts)
    print("Verified additional independent upper-range inequalities on [150,175].")
