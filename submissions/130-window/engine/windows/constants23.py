"""Rebuild every finite input to the rectangle estimates and (W19b)."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys, os, subprocess, json

if not __debug__:
    raise RuntimeError("Leave assertions enabled")
here = Path(__file__).resolve().parent
src = here.parent / "common"
sys.path.insert(0, str(src))
from arithmetic import F, el, eu, lu, ll, ru, read
import moment_table, spline14, slope17, line18, extra19
import line23


def tables():
    # Every inequality involving a kernel uses the actual log-window choice.
    with TemporaryDirectory() as td:
        output = Path(td) / "aperture.json"
        for which, fn in [("0", "shapes-params.json"), ("1", "shapes19.json")]:
            env = dict(os.environ, WINDOW_SIX=which)
            subprocess.run(
                [sys.executable, "-B", str(src / "aperture.py"), str(output)], env=env, check=True
            )
            assert read(output) == read(src / fn)
            print("Kernels", fn, "matched", flush=True)
    assert moment_table.rows() == read(src / "moments12.json")
    assert slope17.gen() == read(src / "slope17.json")
    print("Step frequencies and reduced-ratio moments matched", flush=True)
    assert spline14.verify() and line18.det() == 65
    v = F(5, 6)
    a = 1 - v
    assert 1 + v * (1 + a * a) * 1296 <= 1112
    assert v * (2 + a) / 2 < F(".903") and v < F(".834")
    for ex, c, d in [(222, 38, 62), (234, 42, 70)]:
        q = 64 * v * eu(F(ex, 260)) / 11
        assert q * max(ru(ru(45)), ru(ru(F(27, 8))) * ru(6), ru(ru(2)) * ru(6)) < c
        assert 64 * eu(F(ex, 260)) * ru(v * F(3, 2)) / 11 * 4 < d
        assert v * (3 + a) / 2 * c < F(".834") * d and v * (3 + a) * 65 / 2 < F(".834") * 260
    assert 2 * F(150, 3) + F(34, 3) + lu(F("2.41")) < 113
    assert 2 * F(131, 3) + F(30, 3) + lu(F("2.41")) < 100
    print("Spline, determinant and scale constants checked", flush=True)


def run():
    import rect23, direct19, tags19

    assert line18.verify()
    for x, y, i in [(line18.DIFF, direct19.DIFF, 5), (line18.SUM, direct19.SUM, 6)]:
        assert dict(enumerate(x, i)) == y
    p, q = line23.tables(130, 150)
    assert dict(enumerate(p, 5)) == rect23.DIFF and dict(enumerate(q, 6)) == rect23.SUM
    keys = {j for _, _, a in tags19.rows() for j, _ in a} | {tags19.A, tags19.B, tags19.C}
    n = sum(len(tags19.polynomial_packet(q)[1]) for q in keys)
    print(
        "Both multiplicity lists checked. Boolean majorants, packets and moment plans",
        len(tags19.rows()),
        len(keys),
        n,
        flush=True,
    )
    assert tags19.mixed_menu()


if __name__ == "__main__":
    tables()
    extra19.support()
    run()
    print("All geometric and auxiliary tables matched", flush=True)
