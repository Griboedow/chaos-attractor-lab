"""Path coverings in the exact Case 653 cube, including a long return."""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

import mpmath as mp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research"))
from canonical_cube import model, exact
from certify_raar_cycles import matmul, matvec

iv = mp.iv
mp.mp.dps = iv.dps = 250


def read(path):
    return json.loads((ROOT / "results" / path / "report.json").read_text())


def setup():
    cases = read("canonical-sphere/runs/canonical-sphere-verification01")["cases"]
    row = next(item for item in cases if item["id"] == 653)
    sites = [tuple(map(float.fromhex, s)) for s in row["point_hex"]]
    endpoints = sorted({v for point in sites for v in point})
    assert len(endpoints) == 2 and sorted(sites) == list(product(endpoints, repeat=3))

    def pars(ctx):
        beta, tau = [exact(float.fromhex(v), ctx) for v in row["parameter_hex"]]
        lo, hi = [exact(v, ctx) for v in endpoints]
        return beta, tau, (lo+hi)/2, (hi-lo)/2

    packet = read("canonical-collision/runs/canonical-collision04")
    ret = read("canonical-collision/runs/canonical-homoclinic04")
    assert packet["status"] == ret["status"] == "passed"
    graph = packet["unstable_graph"]
    e = [[Fraction(v) for v in r] for r in graph["E_fraction"]]
    w = [[Fraction(v) for v in r] for r in graph["inverse_fraction"]]
    assert matmul(e, w) == [[int(i == j) for j in range(3)] for i in range(3)]
    assert [r[0] for r in e] == [1, -1, 0] and e[0][1:] == e[1][1:]

    def convert(a):
        return [[iv.mpf(v.numerator)/v.denominator for v in row] for row in a]

    # The archived fixed point enclosure sits inside these widened decimal intervals.
    s, t = [iv.mpf(v) for v in packet["fixed_point"]["center"]]
    for v, pair in zip((s, t), packet["fixed_point"]["box_binary"]):
        for endpoint in pair:
            assert abs(iv.mpf(mp.mpf(tuple(endpoint)))-v) < iv.mpf("1e-210")
    p = [v+iv.mpf(["-1e-210", "1e-210"]) for v in (s, s, t)]
    return pars(mp.mp), pars(iv), p, convert(e), convert(w), iv.mpf(ret["bracket"]["center"])


def sym(a):
    return iv.mpf([-abs(a).b, abs(a).b])


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    pm, pi, p, e, w, mid = setup()
    r, v0, v1 = map(iv.mpf, ("2e-80", "1e-68", "1e-6"))
    width = iv.mpf("1e-120")
    initial = [exact(v, iv)+sym(iv.mpf("1e-10")) for v in (.317, -.211, .419)]
    image, _, radius = model(initial, pi, iv)
    assert radius > 0 and all(iv.mpf(-1.65) < v < iv.mpf(-.08) for v in image)

    def from_chart(center, delta):
        box = [a+b for a, b in zip(center, matvec(e, delta))]
        assert all(iv.mpf(-1.65) < v < iv.mpf(-.08) for v in box)
        return box

    def derivative(box):
        _, matrix, radius = model(box, pi, iv)
        assert radius > 0
        return matmul(matmul(w, matrix), e)

    def max_row(rows):
        return max(sum(abs(v) for v in row).b for row in rows)

    big = derivative(from_chart(p, [sym(r), sym(v1), sym(v1)]))
    flat = derivative(from_chart(p, [sym(r), iv.mpf(0), iv.mpf(0)]))
    assert big[0][0] > iv.mpf("1.56")
    assert max_row([row[1:] for row in big[1:]]) < iv.mpf(".928")
    assert max_row([row[:1] for row in flat[1:]]) < iv.mpf("1e-72")
    assert iv.mpf(".928")**2000*v1 + iv.mpf("1e-72")*r/(1-iv.mpf(".928")) < v0
    assert mid-width > iv.mpf("1.29e-80") and mid+width < r
    assert iv.mpf("1.56")*iv.mpf("1.29e-80") > r

    def propagate(u):
        # Centered mean-value transport. The arbitrary mp.mp centers are re-enclosed at each step.
        a = mp.mpf(u.mid)
        xc = [mp.mpf(p[0].mid)+a, mp.mpf(p[1].mid)-a, mp.mpf(p[2].mid)]
        dc = matvec(w, [v-iv.mpf(t) for v, t in zip(p, xc)])
        delta = [sym(b+c) for b, c in zip(dc, [u, sym(v0), sym(v0)])]
        for _ in range(542):
            center = [iv.mpf(t) for t in xc]
            jac = derivative(from_chart(center, delta))
            fc = model(center, pi, iv, False)
            xc = model(xc, pm, mp.mp, False)
            err = matvec(w, [v-iv.mpf(t) for v, t in zip(fc, xc)])
            delta = [sym(a+b) for a, b in zip(err, matvec(jac, delta))]
        coords = matvec(w, [iv.mpf(t)-v for t, v in zip(xc, p)])
        return [a+b for a, b in zip(coords, delta)]

    whole = propagate(mid+sym(width))
    left = propagate(mid-width)
    right = propagate(mid+width)
    assert max(abs(v).b for v in whole[1:]) < v1
    assert left[0] > iv.mpf("1e-17") and right[0] < iv.mpf("-1e-17")
    h = iv.mpf("0.00261")
    assert iv.exp(-h) + 2*iv.exp(-2542*h) > 1
    print("Case 653 verified one step and two reflected returns of length 2542")


if __name__ == "__main__":
    main()
