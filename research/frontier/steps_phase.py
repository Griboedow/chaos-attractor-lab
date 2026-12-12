"""A graph of exact phase-slip itineraries in sparse Sinkhorn scaling.

Run with Python 3.12 and python-flint 0.9.0. All decisive comparisons use
Arb intervals or integers. See docs/frontier-steps-phase.md.
"""

import json
import sys
from itertools import pairwise
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.closures import steps_sinkhorn as sn
from research.closures.steps_sinkhorn import Iteration, require
from research.frontier import steps_graph as g
from research.frontier.steps_graph import (
    Linear,
    abmat,
    box,
    delta,
    lower_gap,
    norm,
    points,
)

# The single-letter edges are loops on the two certified base cycles.
# All other edges use an excursion followed by a return to one of the bases.
BASE = {"A": 138, "B": 278}
# Length, marked position for the graph coding, parity discrepancies,
# geometric warnings, paired changes.
DATA = {
    "A": (138, None, 0, 1, 1),
    "B": (278, None, 6, 1, 1),
    "AA": (2206, 1753, 2, 16, 15),
    "AB": (2500, 1711, 17, 15, 16),
    "BA": (3180, 2656, 61, 13, 12),
    "BB": (3194, 2518, 69, 11, 11),
}
WEIGHT = 1 << 15
EPS = A(2) ** (-46)
RADIUS = A(2) ** (-34)


def orbit(n, seed):
    ctx.prec = 12 * n + 400
    z = sn.certify(Iteration(), n, seed, expected=2)
    ctx.prec = 224
    p = [[(x + A(0)).mid() for x in row] for row in z]
    require(
        all(norm(delta(x, y)) < RADIUS for x, y in zip(p, z, strict=True)), "anchor"
    )
    return p


def refine(m, frame, x, p, q):
    """Propose dyadic paths with different endpoints fixed in the two frames."""
    for _ in range(12):
        seq = [m.step(t) for t in x[:-1]]
        r = g.residual(x, seq, frame, p)
        r[1] = frame[1] * delta(x[-1], q)
        e = max(max(map(norm, r[:2])), max(map(norm, r[2:])) * WEIGHT)
        if e < EPS / 8:
            return x
        x = Linear(seq, frame).correct(x, r)
    raise ValueError("path refinement")


def validate(m, frames, k, x):
    start, end = frames[k[0]], frames[k[-1]]
    require(len(x) == DATA[k][0] + 1, "length")
    seq = [m.step(t) for t in x[:-1]]
    require(
        all(
            norm(delta(y, v)) < EPS / (4 * WEIGHT)
            for y, (v, j) in zip(x[1:], seq, strict=True)
        ),
        "step residual",
    )
    # Incoming stable and outgoing unstable coordinates supply the inverse.
    L = Linear(seq, (start[0], end[1]))
    # Its neighboring equations read the other coordinates at each end.
    L.frame = (end[0], start[1])
    mags, gain = L.bounds()
    require(gain < A(1) / 5, ("transfer", gain))
    require(max(map(norm, mags)) * EPS < RADIUS, "tube width")
    variation = max(
        norm(abmat(m.step(box(u, RADIUS))[1] - J) * v) * WEIGHT
        for u, J, v in zip(x[:-1], L.jac, mags[:-1], strict=True)
    )
    require(variation < A(1) / 8, ("Jacobian variation", variation))
    print(
        "Edge", k, "transfer and variation", float(gain), float(variation), flush=True
    )


def graph(data):
    g.W = WEIGHT
    g.chunk = 138
    base = {k: orbit(n, sn.SEEDS["sparse"][n]) for k, n in BASE.items()}
    m = Iteration()
    frames = {}
    for k, n in BASE.items():
        t = points(data["frames"][str(n)])
        require(len(t) == 3 and abs(Mat(t).det()) > 0, "frame")
        frames[k] = Mat(t[:1]), Mat(t[1:])
    paths = {k: p + p[:1] for k, p in base.items()}
    for k, states in data["paths"].items():
        a, b = k
        p, q = base[a], base[b]
        x = p * (11 if a == "A" else 8) + points(states) + q + q[:1]
        paths[k] = refine(m, (frames[a][0], frames[b][1]), x, p[0], q[0])
    require(paths.keys() == DATA.keys(), "graph labels")
    for k, x in paths.items():
        validate(m, frames, k, x)
        for j, y in paths.items():
            if k[-1] == j[0]:
                for F in frames[k[-1]]:
                    require(norm(F * delta(x[-1], y[0])) < EPS / 2, "join")
    # The two main cycles have pairwise disjoint position boxes. A single
    # marked position distinguishes each of the four connecting excursions.
    require(not list(g.nondistinct(base["A"] + base["B"], RADIUS)), "base separation")
    for k, x in paths.items():
        pos = DATA[k][1]
        if pos is None:
            continue
        require(0 <= pos < len(x) - 1, "marker position")
        require(
            all(
                lower_gap(x[pos], v) > A(1) / 100
                for j, y in paths.items()
                for i, v in enumerate(y[:-1])
                if (k, pos) != (j, i)
            ),
            "marker separation",
        )
    return {k: x[:-1] for k, x in paths.items()}


def decide(x, y):
    require(x < y or x > y, "classifier threshold")
    return x > y


def dot(x, r):
    return sum(t * A(c) for t, c in zip(x, r.split(), strict=True))


def observations(x, prior):
    """Reproduce the fixed classifier with infinite rather than finite edges.

    prior is the preceding confident phase on both parities, relative to
    this edge's time origin. Every terminal edge must restore that convention.
    """
    states = [box(q, RADIUS) for q in x]
    n = len(x)
    require(n % 2 == 0, "parity")
    axes = [
        "9.5321383451 -6.8051391366 -12.5212672795",
        "-6.2900956803 5.7301053976 1.1515290807",
    ]
    hi = [A("0.4765420257"), A("-0.1640339899")]
    lo = [A("-0.0518565981"), A("-0.6720895127")]
    low = [A("0.308"), A("0.400"), A("-0.030")]
    high = [A("0.327"), A("0.444"), A("-0.021")]
    last = [prior, prior]
    events = [[], []]
    flags = []
    wrong = 0
    for i, u in enumerate(states):
        p = i % 2
        score = dot(u, "9.0413057113 16.6581047648 -0.7839534600")
        wrong += int(decide(score, A("1.7239426096")) != (p == 0))
        v = dot(u, axes[p])
        if decide(v, hi[p]):
            side = 0
        elif not decide(v, lo[p]):
            side = 1
        else:
            side = None
        if side is not None:
            phase = side ^ ((i // 2) & 1)
            if phase != last[p]:
                events[p].append(i)
            last[p] = phase
        if any(t < a or t > b for a, t, b in zip(low, u, high)):
            continue
        require(all(a < t < b for a, t, b in zip(low, u, high)), "marker boundary")
        # In every template the final four states miss the geometric box.
        require(i + 4 < n, "lag across a join")
        dist2 = sum((a - b) ** 2 for a, b in zip(u, states[i + 4]))
        if not decide(dist2, A("0.0452") ** 2):
            flags.append(i)
    require(all((t ^ ((n // 2) & 1)) == prior for t in last), "phase at a join")
    require(
        all(abs(a - b) <= 8 for a, b in zip(*events, strict=True)), "unpaired change"
    )
    return wrong, flags, events


def separated(t, gap):
    return all(y - x > gap for x, y in pairwise(t))


def schedule(paths):
    table = {}
    for k, x in paths.items():
        wrong, marks, events = observations(x, 1)
        require((wrong, len(marks), len(events[0])) == DATA[k][2:], ("counts", k))
        table[k] = (marks, events)
    for k, (M, E) in table.items():
        n = len(paths[k])
        for j, (N, F) in table.items():
            if k[-1] != j[0]:
                continue
            both = M + [n + t for t in N]
            require(separated(both, 36), "merged group")
            for side in (0, 1):
                require(
                    separated(E[side] + [n + t for t in F[side]], 16), "close changes"
                )
            # Every change in the second edge can see a possible warning in
            # the preceding edge. All edges are longer than the 40-step horizon.
            for event in F[0]:
                leads = [n + event - u - 4 for u in both if 8 <= n + event - u <= 40]
                require(leads in ([14], [18]), ("missed event", k, j, event, leads))
            # Every warning in the first edge can see the next edge.
            times = E[0] + [n + t for t in F[0]]
            for u in M:
                hits = sum(8 <= t - u <= 40 for t in times)
                require(hits == int((k, u) != ("AA", 1780)), ("warning", k, j, u, hits))
    print("All graph schedules checked")


def counterexamples(data):
    expected = {
        930: (22, [], [[426], [425]]),
        1008: (21, [902], [[758, 920], [761, 919]]),
    }
    for n, report in expected.items():
        z = orbit(n, data["counterexamples"][str(n)])
        result = observations(z, 0)
        require(result == report, ("counterexample", n, result))
        _, marks, events = result
        require(separated(marks + [n + t for t in marks], 36), "warning spacing")
        require(
            all(separated(e + [n + t for t in e], 16) for e in events), "event spacing"
        )
        misses = [
            t
            for t in events[0]
            if not any(8 <= t - u <= 40 for u in marks + [v - n for v in marks])
        ]
        require(misses == events[0][:1], "missed events")
        print("Missed aligned changes on period", n, misses, flush=True)


def consequences():
    a, b, c, d, e = 138, 2206, 278, 3194, 5680
    for h, sign in [("0.00099625", -1), ("0.00099626", 1)]:

        def term(length, h=h):
            return (-A(h) * length).exp()

        p = 1 - term(a) - term(b)
        q = 1 - term(c) - term(d)
        require(p > 0 and q > 0 and sign * (p * q - term(e)) > 0, "entropy")

    def closure(lengths):
        visited = {0}
        for n in range(2, 22640, 2):
            if any(n - j in visited for j in lengths):
                visited.add(n)
        return visited

    P, Q, R = closure([a, b]), closure([c, d]), closure([a, b, c, d, e])
    missing = []
    for n in range(2, 22640, 2):
        linked = any(n - e - j in R for j in (a, b, c, d))
        if n > 22500:
            require(linked, "period tail")
        if not (n in (a, b, c, d, e) or n - a - b in P or n - c - d in Q or linked):
            missing.append(n)
    require(max(missing) == 22362, "last missing even period")
    print("Entropy between 0.00099625 and 0.00099626. All even periods from 22364.")


if __name__ == "__main__":
    data = json.loads(
        (ROOT / "records/frontier-steps-sparse.json").read_text(encoding="utf-8")
    )
    consequences()
    schedule(graph(data))
    counterexamples(data)
