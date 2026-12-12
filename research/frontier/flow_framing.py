"""When a trapped solenoid cannot be an ambient R^3 attractor.

Check the discrete implications of the framing calculation in
docs/frontier-flow-framing.md. Inputs include the archived knot, slit and
trapping certificates. This test does not recompute the source certificates.
"""
from collections import Counter
from fractions import Fraction as Q
import json
from math import gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SHAPES = ROOT / "results/shape_search_20261121"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"), parse_float=Q)


def need(ok, what):
    if not ok:
        raise ArithmeticError(what)


def depth(d, m, j):
    """First nontrivial cable as long as all prior companion cores are unknots.

    Convention: linking with the increasing model meridian is positive.
    Reversing the orientation of all of three-space has no effect on the test.
    """
    need(d >= 2 and gcd(m, d) == 1, (d, m, j))
    if abs(m) > 1:
        return 1, m
    ell = (d-1)*m + j
    # Relative winding of the core and its fiber push-off. Count all pairs
    # of simultaneous strands during d turns, then divide by the period.
    total = sum(j if a == b else m for a in range(d) for b in range(d))
    need(total == d*ell, "framing sign")
    if ell == 0:
        return None, m
    frame = 0
    for level in range(1, 4):
        q = m+d*frame
        need(gcd(d, q) == 1, "cable must be a knot")
        if abs(q) > 1:
            return level, q
        frame = d*d*frame + ell
    raise ArithmeticError("the third core must suffice")


def fourier():
    certs = read(SHAPES / "braids/certificates.json")["rows"]
    polynomials = read(SHAPES / "braids/core-knots.json")["rows"]
    polys = {p["case"]: p for p in polynomials}
    need(len(certs) == len(polys) == 219, "Fourier count")
    result = Counter()
    for c in certs:
        case, d, j = c["case"], c["degree"], c["fiber_turns"]
        poly = polys.pop(case)
        need(poly["degree"] == d and c["branch_gap_lower_ppm"] > 0 and
             c["radius_upper_ppm"] < 1000000, case)
        if len(poly["alexander_low_to_high"]) > 1:
            result[1] += 1
            continue
        need(poly["alexander_low_to_high"] == [1], case)
        first, *rest = c["harmonics"]
        m, x, y = first
        error = sum(abs(u)+abs(v) for _, u, v in rest)
        # Uniform lower bound on half-apartness throughout deletion of rest.
        margin = Q(2*max(abs(x), abs(y)), d) - error
        need(abs(m) == 1 and margin > 0 and x*x+y*y < c["scale"]**2, case)
        level, second = depth(d, m, j)
        need(level == 2, case)
        result[level] += 1
        print("Fourier Case", case, "d, m, j =", d, m, j,
              "level", level, "meridional index", second)
    need(not polys and result == {1:213, 2:6}, result)
    return result


def atlas():
    selected = read(ROOT / "records/atlas.json")["rows"]
    trials = read(ROOT / "records/atlas-trials/solenoid.json")
    rows = [r for r in selected if r["family"] == "solenoid"] + trials
    need(len(rows) == len({tuple(sorted(r["params"].items())) for r in rows})
         == 384, "atlas count")
    result = Counter()
    for row in rows:
        k = row["params"]
        need(k["a"] > 0 and k["u"] >= 0 and k["c"] >= 0 and
             Q(row["bounds"]["wall"]) > 0 and Q(row["bounds"]["separation"]) > 0,
             row["id"])
        level, meridian = depth(k["d"], k["m"], k["j"])
        need(level is not None, row["id"])
        if level == 3:
            print("Atlas", row["id"], "level", level, "meridional index", meridian)
        result[level] += 1
    need(result == {1:367, 2:16, 3:1}, result)
    return result


def brunnian():
    designs = read(SHAPES / "extension/brunnian/designs.json")["cases"]
    need(len(designs) == 80, "Brunnian count")
    result = Counter()
    for row in designs:
        need(row["degrees"] == [2,3,5] and
             row["fiber_contraction"] == Q(105,1000) and
             row["fiber_offset"] == Q(55,100), row["case"])
        for d in row["degrees"]:
            level, q = depth(d, 1, 0)
            need(level == 2 and q == 1+d*(d-1), row["case"])
            result[level] += 1
    return result


def cubic():
    sheets = read(SHAPES / "frontiers/cubic/certificates.json")["rows"]
    need(len(sheets) == 18, "cubic count")
    result = Counter()
    for row in sheets:
        labels = [0,1,2]
        crossings = Counter()
        need(len(row["cut_directions"]) == 2*row["k"] and
             row["imag_amplitude"] > 0 and row["clearance_units_128"] > 0,
             row["case"])
        for j, slit in enumerate(row["cut_directions"]):
            if slit == 0:
                continue
            need(abs(slit) == 3, "slit coding")
            i = int(slit > 0)
            a,b = labels[i:i+2]
            crossings[tuple(sorted((a,b)))] += (-1)**j*(2*i-1)
            labels[i:i+2] = b,a
        need(labels == [0,1,2] and all(x == 0 for x in crossings.values()),
             row["case"])
        # Derivative on each root sheet has winding equal to the sum of
        # its two pairwise linking numbers, up to the common sign convention.
        level, q = depth(2, 1, 0)
        need(level == 2 and q == 3, row["case"])
        result[level] += len(labels)
    return result


def main():
    need(depth(2, 1, -1) == (None, 1), "zero-framed control")
    need(depth(3, -1, 2) == (None, -1), "mirror control")
    counts = Counter()
    for packet in (fourier, atlas, brunnian, cubic):
        count = packet()
        print(packet.__name__, "by first knotted level", dict(count))
        counts.update(count)
    need(counts == {1:580, 2:316, 3:1}, counts)
    print("Obstructed component records:", sum(counts.values()))


if __name__ == "__main__":
    main()
