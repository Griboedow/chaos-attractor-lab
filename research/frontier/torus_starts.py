"""Certify infinite itineraries reached from small boxes near five archived starts."""

import json
from pathlib import Path

from projection_spheres import Recorder, Sphere, matrix, separate, sinks
from projection_starts import SHIFT, T
from product import A, E, Model, ZERO, col, ctx, diag, entropy, norm, op, point, require, tube

ROOT = Path(__file__).resolve().parents[2]
SPHERES = ROOT / "results/soft-sphere/runs/soft-sphere-cohort01/protocol.json"
TORUS = ROOT / "results/shape_search_20261121/projection"

# Entry time, inverse distance scale in bits, separation from the archived
# orbit, short and long loop lengths, entropy bound.
TESTS = {
    155: [(463, 154, "1.29", 11, 89, "0.01883")],
    251: [(308, 325, "0.08", 1, 27, "0.09060"),
          (246, 268, "0.04", 1, 23, "0.10160"),
          (253, 268, "0.027", 1, 23, "0.10160")],
    394727: [(992, 202, "0.16", 22, 737, "0.00352")],
    1291273: [(1279, 815, "0.54", 7, 455, "0.00675")],
    2189166: [(622, 167, "0.49", 7, 294, "0.00937")],
}


def graph(model, data, short, long, rate):
    centers = [point(x) for x in data["points"]]
    bases = [matrix(q) for q in data["frames"]]
    size, marker = len(centers), data["marker"]
    require(size == short + long - 1 and short <= marker < size, "Loop lengths")
    cube = col([A(0, 1)] * 3)
    boxes = [x + B*cube for x, B in zip(centers, bases, strict=True)]
    # Both loops start at 0. Only its outgoing edge has two choices.
    edges = []
    for first, last in [(1, short), (short, size)]:
        path = [0, *range(first, last), 0]
        edges.extend(zip(path, path[1:]))
    for i, j in edges:
        inverse = bases[j].inv()
        err = inverse * (model.evaluate(centers[i], 1)[0] - centers[j])
        H = inverse * model.evaluate(boxes[i], 1)[1] * bases[i]
        d = H[0, 0].mid()
        H[0, 0] -= d
        r = (err + H*cube).entries()
        require(abs(r[0])+1 < abs(d) and abs(r[1]) < 1 and abs(r[2]) < 1, "Graph edge")
    separate([[boxes[marker]], boxes[:marker] + boxes[marker+1:]], A("0.02"))
    separate([[box] for box in boxes[:short]], A("0.10"))
    for box in boxes:
        J = model.evaluate(box + cube*A("1e-8"), 1)[1]
        require(op(J) < 128, "Lipschitz bound")
    entropy(short, long, rate)
    return centers[0], bases[0].inv(), boxes


def label(model, box):
    require(model.linked and model.mix == 0 and model.warp == 0 and model.S == E, "Hard selection")
    v = model.evaluate(box, 0)[0]
    a = tube(v, model.radius)[2]
    b = tube(T*(v-SHIFT), model.radius)[2]
    require(a < b or b < a, "Unresolved torus choice")
    return 1 if a < b else 2


def propagate(model, x, direction, steps, expected=None):
    """Center trajectory and derivative of a segment on the full parameter interval."""
    cube = col([A(0, 1)] * 3)
    linear = derivative = direction
    errors = []
    for j in range(steps):
        box = x + derivative*A(0, 1)
        if expected is not None and j == 1042:
            require(label(model, box) == expected, "Step 1042")
        J = model.evaluate(box, 1)[1]
        mid = x.mid()
        x = model.evaluate(mid, 1)[0] + J*(x-mid)
        # Propagate each old uncertainty by the midpoint matrix. One fresh
        # box accounts for all the uncertainty in this step's Jacobian.
        P = J.mid()
        linear = P * linear
        errors = [P*H for H in errors]
        errors.append(diag([z.abs_upper() for z in ((J-P)*derivative).entries()]))
        delta = sum((H*cube for H in errors), ZERO)
        derivative = linear + delta
        if len(errors) >= 28:
            errors = [diag([z.abs_upper() for z in delta.entries()])]
    return x, derivative


def entrance(model, start, row, test, center, inverse, first):
    steps, bits, gap = test[:3]
    require(row["steps"] == steps, "Entry time")
    power = 1400 if model.number in (394727, 1291273) else 550
    t, r = [A(int(row[key])) / (1 << power) for key in ("offset", "radius")]
    require(0 < abs(r) and A(2)**(-bits-1) < abs(t)-abs(r), "Inner distance")
    side = A(2)**(-2850 if power == 1400 else -1180)
    transverse = col([0, A(0, side), A(0, side)])
    require(abs(t)+abs(r)+norm(transverse) < A(2)**-bits, "Outer distance")
    e = point([1, 0, 0])
    hard = model.number == 1291273
    x, derivative = propagate(model, start + e*t + transverse, e*r, steps, 2 if hard else None)
    value = inverse*(x-center)
    slope = inverse*derivative
    require(norm(value) < A("0.15") and norm(slope-2*e) < A("0.15"), "Crossing")
    if hard:
        ref = propagate(model, start + transverse, ZERO, steps, 1)[0]
        print("Case 1291273, opposite choices at step 1042 on two transverse squares")
    else:
        ref = model.evaluate(start, steps)[0]
    require(sum(v*v for v in (ref-first).entries()).sqrt() > A(gap), "Archived orbit separation")
    print(f"Case {model.number}, step {steps}, radius < 2^-{bits}, distance > {gap}", flush=True)
    return t, abs(r)


def main():
    data = json.loads((ROOT / "records/frontier-torus-starts.json").read_text())
    spheres = json.loads((ROOT / "records/frontier-projection-spheres.json").read_text())
    torus = json.loads((ROOT / "records/product-branches.json").read_text())
    for case, tests in TESTS.items():
        ctx.prec = 220
        if case in (394727, 1291273):
            path = ROOT / f"records/frontier-torus-starts-{case}.json"
            data[str(case)] = [json.loads(path.read_text())]
        if case in (2189166, 394727, 1291273):
            start = point(json.loads((TORUS / f"case-{case}.json").read_text())["initial"])
            require(start == point([0.31700000166893005, -0.210999995470047, 0.4189999997615814]), "Torus start")
            source = torus[str(case)]
            model = Model(case)
        else:
            start = point(json.loads(SPHERES.read_text())["starts"][0])
            require(start == point([0.317, -0.211, 0.419]), "Sphere start")
            source = spheres[str(case)]["source"]
            model = Sphere(case)
        chart = Recorder(model, source)
        chart.chain(source["snap"])
        groups = [chart.boxes]
        if case == 155:
            groups.extend(sinks(model, spheres["155"]["sinks"]))
        intervals = []
        for i, (row, test) in enumerate(zip(data[str(case)], tests, strict=True)):
            ctx.prec = 220
            block = spheres["251"]["saddles"][i] if case == 251 else row["graph"]
            center, inverse, boxes = graph(model, block, *test[3:])
            groups.append(boxes)
            ctx.prec = 3000 if case in (394727, 1291273) else 1280
            # Rebuild at the higher precision for the exact archived orbit.
            high = type(model)(case)
            t, r = entrance(high, start, row, test, center, inverse, boxes[0])
            for s, h in intervals:
                require(abs(t-s) > r+h, "Overlapping entry intervals")
            intervals.append((t, r))
        separate(groups, A("0.01"))


if __name__ == "__main__":
    main()
