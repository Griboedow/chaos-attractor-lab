"""Recompute the strict traps, cycles and entropy witnesses in projection-closures.md."""
import argparse
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

import mpmath as mp

ROOT = Path(__file__).resolve().parents[2]
SHAPES = "shape_search_20261121/projection"
sys.path.insert(0, str(ROOT / "research" / SHAPES))
import certify_cycles as orbit
import certify_raar_cycles as circles

iv = mp.iv
mp.mp.dps = iv.dps = 210


def read(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def sphere_case():
    report = read("results/canonical-sphere/runs/canonical-sphere-verification01/report.json")
    data = next(row for row in report["cases"] if row["id"] == 163)
    beta, tau = map(float.fromhex, data["parameter_hex"])
    sites = [list(map(float.fromhex, row)) for row in data["point_hex"]]
    eq = read("records/portrait-equations.json")["equations"]["canonical-sphere"]["exact"]
    eq = json.loads(eq.split("```json")[1].split("```")[0])
    spec = eq["Case 163"]
    assert (beta, tau, sites) == (spec["beta"], spec["tau"], spec["sites_xyz"])
    a, b, c, d = sites
    assert b == [a[0], -a[2], -a[1]] and c[1] == -c[2] and d[1] == -d[2]
    assert iv.mpf(a[1]) + iv.mpf(a[2]) == iv.mpf(1.6) and tau == 0.1
    assert eq["shared_initial_xyz"] == [.317, -.211, .419]
    return dict(initial=eq["shared_initial_xyz"], parameters=dict(beta=beta, tau=tau, sites=sites))


def sphere_jet(initial, period, rec, ctx):
    p = rec["parameters"]
    beta = orbit.exactfloat(p["beta"], ctx)
    tau = orbit.exactfloat(p["tau"], ctx)
    sites = [[orbit.exactfloat(v, ctx) for v in b] for b in p["sites"]]
    basis = orbit.eye(ctx)
    x = [orbit.Jet(v, row) for v, row in zip(initial, basis)]
    path = []
    for _ in range(period):
        path.append([u.v for u in x])
        weights = [(-sum((u-v).square() for u, v in zip(x, b)) / tau).exp(ctx) for b in sites]
        m = [sum(w*b[i] for w, b in zip(weights, sites)) / sum(weights) for i in range(3)]
        v = [u*2-t for u, t in zip(m, x)]
        r = sum(u.square() for u in v).sqrt(ctx)
        x = [(u/r*2-u+t)*(beta/2) + e*(1-beta) for u, t, e in zip(v, x, m)]
    return [u.v for u in x], [u.d for u in x], path


def inner_box(center, radius):
    r = iv.mpf(radius)
    return [iv.mpf([(v-r).a, (v+r).b]) for v in center]


def rounded(box):
    point = [float(v.a) for v in box]
    assert all(abs(v-orbit.exactfloat(t, iv)) < iv.mpf("1e-13") for v, t in zip(box, point))
    return point


def binary64(v):
    return struct.unpack(">Q", struct.pack(">d", v))[0]


def circles_case():
    rows = read("results/raar-circles/render/analysis.json")["runs"]
    row = next(item for item in rows if item["id"] == 1483)
    beta, r, angle, *center = row["params"]
    angle = orbit.exactfloat(angle, iv)
    trig = [iv.cos(angle), iv.sin(angle)]
    co, si = [float(t.a) for t in trig]
    assert all(abs(t-orbit.exactfloat(value, iv)) < iv.mpf("1e-15")
               for value, t in zip((co, si), trig))
    # Kind 4 interprets the first rows as center and (radius, cosine, sine).
    return dict(initial=row["start"], raw=row["params"], parameters=dict(beta=beta, inv_tau=1,
                sites=[center, [r, co, si], [0]*3, [0]*3]))


def circles_jet(initial, period, rec, ctx):
    p = [orbit.exactfloat(v, ctx) for v in rec["raw"]]
    result, matrix, path, axes = circles.iterate(initial, p, period, ctx)
    assert min(axes) > 0
    return result, matrix, path


def verify(case, binary):
    if case == 163:
        rec = sphere_case()
        certs = read("records/projection-cycles.json")["cycles"]
        method = sphere_jet
        kind, step, warm = 3, 256, 40
        expect = [(1, 1), (5, 2), (9, 1)]
    elif case == 1483:
        rec = circles_case()
        certs = read("records/projection-circle-cycles.json")["cycles"]
        method = circles_jet
        expect = [(8, 1), (5, 1), (10, 1)]
        kind, step, warm = 4, 256, 0
    else:
        directory = ROOT / "results" / SHAPES
        rec = read(directory / f"case-{case}.json")
        assert rec["case"] == case and not rec["parameters"]["second_ring"]
        assert rec["parameters"]["major_radius"] == 1
        certs = [cert for folder in ("sinks", "cycles") for cert in
                 read(directory / folder / f"cycles-{case}.json")["cycles"]]
        method = orbit.iterate
        kind, step, warm = 5, 128, 0
        expect = [(1, 0), (5, 1), (1, 2), (5, 2), (6, 2)]

    x0 = [orbit.exactfloat(v, iv) for v in rec["initial"]]
    x = inner_box(x0, "1e-120")
    if warm:
        x, _, _ = method(x, warm, rec, iv)
    if case == 163:
        assert x[1] + x[2] < -iv.mpf("0.04")
    targets, verified = [], []
    for cert in certs:
        p = cert["period"]
        radius = "1e-52"
        proof = orbit.verify(cert, rec, radius, iterate_model=method)
        verified.append((p, proof["unstable_dimension"]))
        box = inner_box([iv.mpf(v) for v in cert["center"]], radius)
        if case == 163:
            if p in (1, 5):
                assert box[1] == -box[2]
            if p == 5:
                _, jac, _ = method(box, p, rec, iv)
                assert abs(orbit.det(jac)) > 0
                assert jac[1][1] + jac[1][2] > iv.mpf("1.25")
            if p == 9:
                assert box[1] + box[2] < 0
        targets += rounded(box)
    assert verified == expect
    if case == 1483:
        start = [orbit.exactfloat(v, iv) for v in (.317, -.211, .419)]
        image, _, _ = circles_jet(inner_box(start, "1e-120"), 80, rec, iv)
        targets += rounded(image)
    pars = rec["parameters"]
    assert len(pars["sites"]) == 4 and all(len(b) == 3 for b in pars["sites"])
    values = [pars["beta"], pars["tau" if case == 163 else "inv_tau"],
              pars.get("tube_radius", 0), *rounded(x), *sum(pars["sites"], []), *targets]
    numbers = [kind, step, len(targets)//3, *map(binary64, values)]
    print(f"Case {case}, verified (period, unstable index) {verified}", flush=True)
    result = subprocess.run([binary], input=" ".join(map(str, numbers)), text=True,
                            stdout=subprocess.PIPE, check=True)
    print("cells evaluations leaves strip_tests tested_boxes", result.stdout.strip(), flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--case", type=int, choices=[163, 1483, 516308])
    args.add_argument("--cxx", default="g++")
    options = args.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "projection"
        subprocess.run([options.cxx, "-std=c++20", "-O3", "-fno-fast-math", "-ffp-contract=off",
                        Path(__file__).with_suffix(".cpp"), "-o", binary], check=True)
        for case in [options.case] if options.case else [163, 1483, 516308]:
            verify(case, binary)


if __name__ == "__main__":
    main()
