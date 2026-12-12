"""Four cyclic classes in two positive 3-by-2 Sinkhorn maps.

Run with Python 3.12 and python-flint 0.9.0. All decisive comparisons use
Arb intervals or integers. See docs/frontier-steps-positive.md.
"""

import json
import sys
from math import gcd
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.closures import steps_sinkhorn as sn
from research.closures.steps_sinkhorn import Iteration, require
from research.frontier import steps_graph as g
from research.frontier.steps_graph import Linear, abmat, box, delta, norm, points

# Period, cyclic shift, phase, copies at departure, copies at arrival.
VERTICES = {
    150: {"A": (40, 10, 2, 70, 11), "B": (80, 68, 1, 47, 6)},
    987: {"A": (40, 4, 0, 30, 6), "B": (76, 30, 0, 15, 3)},
}
# Length and distinguished position of each nonbase edge.
EXCURSIONS = {
    150: {
        "AA": (3748, 3196),
        "AB": (3543, 2848),
        "BA": (4497, 3847),
        "BB": (4640, 3968),
    },
    987: {
        "AA": (1640, 1298),
        "AB": (1776, 1338),
        "BA": (1652, 1277),
        "BB": (1788, 1277),
    },
}
WEIGHT = 1 << 15
EPS = A(2) ** (-42)
RADIUS = A(2) ** (-34)


def archive(no):
    rows = json.loads(sn.RUNS.read_text(encoding="utf-8"))["runs"]
    (row,) = [t for t in rows if t["case"] == no]
    return row


def anchors(no, row):
    base = {}
    for key, (n, shift, *_) in VERTICES[no].items():
        ctx.prec = 12 * n + 400
        states = sn.certify(Iteration(row), n, sn.SEEDS[no][n], expected=2)
        ctx.prec = 224
        p = [[(u + A(0)).mid() for u in x] for x in states]
        require(
            all(norm(delta(x, y)) < RADIUS for x, y in zip(p, states, strict=True)),
            "anchor",
        )
        base[key] = p[shift:] + p[:shift]
    return base


def refine(m, frame, x, p, q):
    """Propose dyadic paths with different endpoints in the two frames."""
    for _ in range(12):
        seq = [m.step(t) for t in x[:-1]]
        r = g.residual(x, seq, frame, p)
        r[1] = frame[1] * delta(x[-1], q)
        e = max(max(map(norm, r[:2])), max(map(norm, r[2:])) * WEIGHT)
        if e < EPS / 32:
            return x
        x = Linear(seq, frame).correct(x, r)
    raise ValueError("path refinement")


def phase(no, index, state):
    x, z, y = state
    margin = A(1) / (10 if no == 150 else 100)
    negative = index % 4 in (0, 3)
    require(y < -margin if negative else y > margin, "column phase")
    v = (x if negative else z) + A(1) / 4
    require(v < -margin if index % 2 == 0 else v > margin, "row phase")


def validate(no, m, frames, k, x):
    start, end = frames[k[0]], frames[k[-1]]
    first = VERTICES[no][k[0]][2]
    require((first + len(x) - 1) % 4 == VERTICES[no][k[-1]][2], "phase mismatch")
    for i, u in enumerate(x):
        phase(no, first + i, box(u, RADIUS))
    seq = [m.step(t) for t in x[:-1]]
    require(
        all(
            norm(delta(y, v)) < EPS / (25 * WEIGHT)
            for y, (v, _) in zip(x[1:], seq, strict=True)
        ),
        "step residual",
    )
    g.chunk = len(seq) if len(k) == 1 else 40
    L = Linear(seq, (start[0], end[1]))
    # The neighbors read the remaining two projections.
    L.frame = (end[0], start[1])
    mags, gain = L.bounds()
    require(gain < A(62 if k == "B" else 94) / 100, ("transfer", gain))
    require(max(map(norm, mags)) * EPS < RADIUS, "tube width")
    variation = max(
        norm(abmat(m.step(box(u, RADIUS))[1] - J) * v) * WEIGHT
        for u, J, v in zip(x[:-1], L.jac, mags[:-1], strict=True)
    )
    require(variation < A(1) / 100, ("Jacobian variation", variation))
    print(
        "Case",
        no,
        "edge",
        k,
        "transfer and variation",
        float(gain),
        float(variation),
        flush=True,
    )


def graph(no):
    data = json.loads(
        (ROOT / f"records/frontier-steps-positive-{no}.json").read_text(
            encoding="utf-8"
        )
    )
    g.W = WEIGHT
    row = archive(no)
    base = anchors(no, row)
    m = Iteration(row)
    frames = {}
    for k in base:
        t = points(data["frames"][k])
        require(len(t) == 3 and abs(Mat(t).det()) > 0, "frame")
        frames[k] = Mat(t[:1]), Mat(t[1:])
    paths = {k: p + p[:1] for k, p in base.items()}
    for k, (length, pos) in EXCURSIONS[no].items():
        i, j = k
        p, q = base[i], base[j]
        pre, post = VERTICES[no][i][3], VERTICES[no][j][4]
        x = p * pre + points(data["paths"][k]) + q * post + q[:1]
        require(len(x) == length + 1 and 0 <= pos < length, "edge size")
        paths[k] = refine(m, (frames[i][0], frames[j][1]), x, p[0], q[0])
    for k, x in paths.items():
        validate(no, m, frames, k, x)
        for j, y in paths.items():
            if k[-1] == j[0]:
                for F in frames[k[-1]]:
                    require(norm(F * delta(x[-1], y[0])) < EPS / 25, ("join", k, j))
    require(not list(g.nondistinct(base["A"] + base["B"], RADIUS)), "base separation")
    for k, (_, pos) in EXCURSIONS[no].items():
        require(
            all(
                g.lower_gap(paths[k][pos], v) > A(1) / 100
                for j, y in paths.items()
                for i, v in enumerate(y[:-1])
                if (k, pos) != (j, i)
            ),
            "marker separation",
        )
    consequences(no, {k: len(v) - 1 for k, v in paths.items()})
    return frames, paths


def consequences(no, lengths):
    a, b = lengths["A"], lengths["AA"]
    c, d = lengths["B"], lengths["BB"]
    e = lengths["AB"] + lengths["BA"]
    require(gcd(a, b, c, d, e) == 4, "cyclic classes")
    lo, tail, threshold = {150: (94576, 41736, 33736), 987: (182846, 4076, 4076)}[no]
    for h, sign in [(lo, -1), (lo + 1, 1)]:

        def term(length, h=h):
            return (-A(h) * length / 10**8).exp()

        p = 1 - term(a) - term(b)
        q = 1 - term(c) - term(d)
        require(p > 0 and q > 0 and sign * (p * q - term(e)) > 0, "entropy")

    def closure(entries):
        visited = {0}
        for n in range(4, tail + a, 4):
            if any(n - j in visited for j in entries):
                visited.add(n)
        return visited

    P, Q, R = closure([a, b]), closure([c, d]), closure([a, b, c, d, e])
    missing = []
    for n in range(4, tail + a, 4):
        linked = any(n - e - j in R for j in (a, b, c, d))
        if n >= tail:
            require(linked, "period tail")
        if not (n in (a, b, c, d, e) or n - a - b in P or n - c - d in Q or linked):
            missing.append(n)
    require(max(missing) + 4 == threshold, "last missing period")
    print("Case", no, "entropy above", lo / 10**8, "all multiples of 4 from", threshold)


if __name__ == "__main__":
    for number in VERTICES:
        graph(number)
