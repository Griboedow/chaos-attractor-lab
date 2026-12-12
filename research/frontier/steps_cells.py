"""Exact Sinkhorn graph futures inside single starting cells.

Run with Python 3.12 and python-flint 0.9.0. All decisive tests use Arb
intervals or integers. See docs/frontier-steps-cells.md.
"""

import argparse
import json
import sys
from itertools import pairwise
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.closures.steps_sinkhorn import Iteration, dyadic, require
from research.frontier import steps_graph as g
from research.frontier import steps_phase as phase
from research.frontier import steps_positive as pos
from research.frontier import steps_rounding as rnd
from research.frontier.steps_graph import box, delta, norm, points

# Center steps, splice, initial weight exponent, displacement exponent.
POSITIVE = {150: (18501, 2839, 86, 147), 987: (8453, 12, 85, 137)}
SPARSE = {
    4: (11760, 1787, 55, 157),
    0: (5190, 8411, 42, 96),
    1: (11564, 5439, 42, 183),
    2: (8466, 7271, 42, 124),
    3: (11940, 6665, 42, 159),
    5: (5394, 9751, 42, 87),
    6: (7018, 8995, 42, 105),
}
# Zero denotes the balanced Case 987 archive. The other six triples are
# the marker runner's six starting literals rounded to binary64.
STARTS = [
    pos.archive(987)["starting_state"],
    [0.18, -0.07, 0.04],
    [-0.13, 0.37, -0.21],
    [0.04, 0.01, 0.09],
    [-0.14, -0.27, 0.33],
    [0.41, -0.09, -0.36],
    [0.21, 0.25, 0.18],
]
EPS = A(2) ** -164


def dimension(m, paths, frames, radius, value, backward=False):
    """Check that the weighted two-vertex matrix has spectral radius above one."""
    scale = {k: g.scatter(*f) for k, f in frames.items()}
    terms = {}
    s = A(value) / 10000
    for k, p in paths.items():
        a, b = k[0], k[-1]
        matrices = [m.step(box(u, radius))[1] for u in p[:-1]]
        if backward:
            a, b = b, a
            matrices = [J.inv() for J in reversed(matrices)]
        end = scale[b]
        inverse = scale[a].inv()
        bounds = [
            norm(end * rnd.joined_product(matrices, t) * inverse) for t in (1, 2, 4, 8)
        ]
        terms[k] = (-s * max(A(2), min(bounds)).log()).exp()
    x = terms["A"] + terms["AA"]
    y = terms["B"] + terms["BB"]
    root = (x + y + ((x - y) ** 2 + 4 * terms["AB"] * terms["BA"]).sqrt()) / 2
    require(root > 1, ("dimension", root))
    print(
        "Past" if backward else "Future",
        "dimension bound",
        float(s),
        "spectral radius",
        float(root),
        flush=True,
    )


def prefix(m, seed, settings, tail, base, frame, name, no=None):
    """Reach a base passage at B from a slice of the indicated starting cell."""
    i, j, k, shift = settings
    require(0 <= j < len(tail) and len(base) > 1, "template sizes")
    start = list(map(dyadic, seed))
    require(all(abs(v) > A(1) / 128 for v in start), "binary64 spacing")
    require(
        all(
            norm(delta(m.step(u)[0], v)) * rnd.WEIGHT < EPS / 25
            for u, v in pairwise(base)
        ),
        "smallest base defect",
    )
    x = []
    u = start
    for _ in range(i):
        x.append(u)
        u = [v.mid() for v in m.step(u)[0]]
    x += tail[j:] + base[:1]
    require(len(x) > i + 1, "prefix size")
    S0 = Mat([[1, 0, 0]])
    x = rnd.refine(m, (S0, frame[1]), x, start, base[0], EPS)
    err, gain, variation = rnd.check_prefix(
        m, x, start, base, frame, S0, i, k, EPS, divisor=25, reserve=6
    )
    diff = norm(delta(x[0], start))
    require((diff + err) * (A(2) ** shift) < 1, "displacement upper bound")
    require(
        (g.lower_gap(x[0], start) - err) * (A(2) ** shift) > A(1) / 2,
        "displacement lower bound",
    )
    if no is not None:
        first = 0 if no == 150 else 3
        require((first + len(x) - 1) % 4 == pos.VERTICES[no]["B"][2], "phase join")
        for t, u in enumerate(x):
            pos.phase(no, first + t, box(u, rnd.RADIUS))
    else:
        require(len(x) - 1 + 278 <= 20000, "first full B before warm-up ends")
    print(
        name,
        "prefix length",
        len(x) - 1,
        "displacement exponent",
        shift,
        "transfer and variation",
        float(gain),
        float(variation),
        flush=True,
    )
    return x


def positive(no):
    frames, paths = pos.graph(no)
    row = pos.archive(no)
    ctx.prec = 608
    m = Iteration(row)
    dimension(m, paths, frames, pos.RADIUS, 660 if no == 150 else 630)
    dimension(m, paths, frames, pos.RADIUS, 159 if no == 150 else 154, backward=True)
    b = paths["B"]
    source = "AB" if no == 150 else "B"
    tail = paths[source][:-1] + b[:-1] * (20 if no == 150 else 22)
    prefix(
        m, row["starting_state"], POSITIVE[no], tail, b, frames["B"], f"Case {no}", no
    )


def sparse():
    data = json.loads(
        (ROOT / "records/frontier-steps-sparse.json").read_text(encoding="utf-8")
    )
    paths = phase.graph(data)
    phase.schedule(paths)
    frames = {}
    for k, n in phase.BASE.items():
        t = points(data["frames"][str(n)])
        frames[k] = Mat(t[:1]), Mat(t[1:])
    ctx.prec = 608
    m = Iteration()
    # The sparse verifier omits the duplicate endpoints. Products read all
    # nonterminal positions only. Add one terminal placeholder for this test.
    complete = {k: p + paths[k[-1]][:1] for k, p in paths.items()}
    dimension(m, complete, frames, phase.RADIUS, 447)
    dimension(m, complete, frames, phase.RADIUS, 94, backward=True)
    b = complete["B"]
    x = prefix(
        m,
        STARTS[4],
        SPARSE[4],
        paths["AB"] + paths["B"] * 6,
        b,
        frames["B"],
        "Sparse start 4",
    )
    # The first refined connection is a guess for the ends of the other
    # six. The entire result is rechecked for each starting cell.
    tail = x[: -1 - 2 * len(paths["B"])]
    for index, parameters in SPARSE.items():
        if index != 4:
            prefix(
                m,
                STARTS[index],
                parameters,
                tail,
                b,
                frames["B"],
                f"Sparse start {index}",
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case", choices=["150", "987", "sparse"], help="Verify one map"
    )
    args = parser.parse_args()
    for no in POSITIVE:
        if args.case in (None, str(no)):
            positive(no)
    if args.case in (None, "sparse"):
        sparse()
