"""Excluded symbolic dynamics in five sign-Yogi rounding cells.
Run from the root with Python 3.12 and python-flint 0.9.0.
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
from research.closures.optimizer_switch import get
from research.frontier import steps_graph as g
from research.frontier.steps_graph import (
    Linear,
    abmat,
    box,
    delta,
    dyadic,
    norm,
    points,
    require,
)
from research.frontier.steps_rounding import joined_product

# Base and excursion lengths, positive switch counts, marker offset,
# prefix length, entropy floor (1e-8), transverse dimension floor (1e-4).
CHECKS = {
    44: ((4, 354), (3, 259), 175, 1607, 933872, 154),
    7590: ((11, 1085), (8, 800), 241, 2227, 312281, 58),
    4214: ((57, 3660), (37, 2375), 2981, 11721, 83761, 89),
    125: ((38, 1208), (24, 764), 795, 3574, 211867, 162),
    670: ((48, 9456), (34, 6697), 4736, 22964, 41514, 220),
}
W = 1 << 23
EPS = A(2) ** -96
RADIUS = A(2) ** -69


class Yogi:
    def __init__(self, no, *, widen=False):
        radius = A(0, A(2) ** -224) if widen else A(0)
        self.b, self.c, self.e = (dyadic(t) + radius for t in get(no, "parameters"))
        require(0 < self.b < 1 and 0 < self.c < 1 and self.e > 0, "parameters")

    def step(self, t, sign=None):
        b, c, e = self.b, self.c, self.e
        x, m, v = t
        s = v - x * x
        require(v > 0 and abs(s) > 0, "strict branch")
        a = 1 - b
        h = (1 - c) * (sign if sign is not None else (1 if s > 0 else -1))
        M = b * m + a * x
        V = v - h * x * x
        require(V > 0, "positive output")
        w = V.sqrt()
        d = w + e
        dv = -2 * h * x
        f = M / (2 * w * d * d)
        return [x - M / d, M, V], Mat(
            [[1 - a / d + f * dv, -b / d, f], [a, b, 0], [dv, 0, 1]]
        )


def tie(t):
    x, _, v = t
    return Mat([[v - x * x]]), Mat([[-2 * x, 0, 1]])


def refine(model, x, frame, left, right):
    """Propose centers only. Every final branch and residual is rechecked."""
    signs = [1 if v > z * z else -1 for z, _, v in x[:-1]]
    for _ in range(15):
        seq = [model.step(t, a) for t, a in zip(x[:-1], signs, strict=True)]
        S, U = frame
        res = g.residual(x, seq, frame, left)
        if right is None:
            res[1], U = tie(x[-1])
        else:
            res[1] = U * delta(x[-1], right)
        err = max(max(map(norm, res[:2])), max(map(norm, res[2:])) * W)

        if err < EPS / 64:
            return x
        x = Linear(seq, (S, U)).correct(x, res)
    raise ArithmeticError("refinement")


def edge_gain(L):
    """Read endpoint projections before taking absolute values on short loops."""
    S, U = L.frame
    r = S.nrows()

    Sa = Mat([[int(i == j) for j in range(r)] for i in range(3)])
    Ub = Mat([[int(i == j + r) for j in range(3 - r)] for i in range(3)])
    p = S * L.inv[-1]
    q = U * L.inv[0]
    P = p * Sa
    Q = q * Ub
    s = norm(p * Ub)
    u = norm(q * Sa)
    for i in reversed(range(L.n)):
        s += norm(P * L.a[i + 1]) / W
        P = P * L.left[i]
    for i in range(L.n):
        Q = Q * L.right[i]
        u += norm(Q * L.b[i + 1]) / W
    return max((s + norm(P)).upper(), (u + norm(Q)).upper())


def validate(m, x, frame, final, scale=None):
    """Check all step rows, output gain and tube containment."""
    weights = [A(1)] * len(x) if scale is None else scale
    ratios = [b / a for a, b in pairwise(weights)]
    seq = [m.step(t) for t in x[:-1]]
    err = max(
        norm(delta(y, v)) * w
        for y, (v, _), w in zip(x[1:], seq, weights[1:], strict=True)
    )
    require(err * W < EPS / 32, "step defect")
    L = Linear([(f, J * a) for (f, J), a in zip(seq, ratios, strict=True)], frame)
    L.frame = final
    g.chunk = len(x)
    mags, gain = L.bounds()
    if len(x) < 100:
        gain = edge_gain(L)
    limit = A(3) / 5 if len(x) < 100 else A(1) / 10000
    require(gain < limit, ("endpoint transfer", gain))
    require(max(map(norm, mags)) * EPS < RADIUS, "tube width")
    variation = max(
        norm(abmat(m.step(box(u, RADIUS / w))[1] * a - J) * v) * W
        for u, w, a, J, v in zip(
            x[:-1], weights[:-1], ratios, L.jac, mags[:-1], strict=True
        )
    )
    require(variation < A(1) / 100, ("step derivative", variation))
    return mags


def contact_test(model, wide, data, left, p, frame):
    """A backward orbit to any sufficiently small positive switch value."""
    S, U = frame
    raw = left + points(data["contact"])
    path = refine(model, raw, frame, p[0], None)
    require(len(path) - 1 == 5192, "terminal path length")
    require(norm(S * delta(path[0], p[0])) < EPS / 32, "contact join")
    val, row = tie(path[-1])
    require(norm(val) < EPS / 32, "terminal residual")
    mags = validate(wide, path, (S, row), (Mat([[0, 0, 0]]), U))
    require(2 * RADIUS * norm(mags[-1]) < A(1) / 100, "terminal derivative")
    x, m, _ = box(path[-1], RADIUS)
    require(
        x < 0 and m < 0 and A(1) / 2 < wide.c < A(2) / 3,
        "forbidden contact",
    )


def graph_test(no, model, frame, loops):
    lengths, counts, mark, _, entropy, dimension = CHECKS[no]
    require(tuple(len(x) - 1 for x in loops) == lengths, "lengths")
    require(
        lengths[0] < 99 < lengths[1] and lengths[1] >= 18 * lengths[0], "decay rate"
    )
    require(
        tuple(sum(v > x * x for x, _, v in t[:-1]) for t in loops) == counts,
        "switch counts",
    )
    require(counts[0] * lengths[1] != counts[1] * lengths[0], "switch frequencies")
    for x in loops:
        validate(model, x, frame, frame)
        for y in loops:
            for H in frame:
                require(norm(H * delta(x[-1], y[0])) < EPS / 32, "loop join")
    g.injection(model, loops, [mark])
    for h, sign in ((entropy, 1), (entropy + 1, -1)):
        require(
            sign * (sum((-A(h) * n / 10**8).exp() for n in lengths) - 1) > 0, "entropy"
        )
    T = g.scatter(*frame)
    inverse = T.inv()
    lipschitz = []
    for loop in loops:
        J = [model.step(box(u, RADIUS))[1] for u in loop[:-1]]
        bounds = [norm(T * joined_product(J, k) * inverse) for k in (1, 2, 4, 8)]
        lipschitz.append(max(A(2), min(bounds)))
    require(sum(L ** (-A(dimension) / 10000) for L in lipschitz) > 1, "dimension")
    print("Case", no, "loop lengths", lengths, "entropy >", entropy / 10**8, flush=True)


def prefix_test(no, model, wide, data, p, right, frame):
    S, U = frame
    s = S.nrows()
    start = list(map(dyadic, get(no, "exact")))
    require(all(abs(t) > A(1) / 1024 for t in start), "rounding cell spacing")
    ctx.prec = 1200
    z = start
    x = []
    i = data["seed_at"]
    for _ in range(i):
        x.append(z)
        z = [v.mid() for v in model.step(z)[0]]
    ctx.prec = 320
    x = [[(v + A(0)).mid() for v in t] for t in x] + p[data["seed_shift"] :] + right
    S0 = Mat(g.ident(3).tolist()[:s])
    prefix = refine(model, x, (S0, U), start, p[0])
    require(len(prefix) - 1 == CHECKS[no][3], "prefix length")
    k = 80
    weights = [A(2) ** max(0, (k * (i - j)) // i) for j in range(len(prefix))]
    require(weights[-1] == 1, "terminal weight")
    require(
        weights[0] * norm(S0 * delta(prefix[0], start)) < EPS / 32, "initial residual"
    )
    for F in frame:
        require(norm(F * delta(prefix[-1], p[0])) < EPS / 32, "prefix join")
    mags = validate(wide, prefix, (S0, U), (S, Mat([[0, 0, 0]])), weights)
    err = norm(mags[0]) * EPS / weights[0]
    require(norm(delta(prefix[0], start)) + err < A(2) ** -159, "start distance")
    print(
        "Case",
        no,
        "prefix length",
        len(prefix) - 1,
        "dimension >",
        s + CHECKS[no][-1] / 10000,
        flush=True,
    )


def verify(no):
    ctx.prec = 320
    g.W, g.eps, g.radius = W, EPS, RADIUS
    data = json.loads(
        (ROOT / f"records/frontier-discrete-{no}.json").read_text(encoding="utf-8")
    )
    model = Yogi(no)
    require(A(3) / 5 * (A(1) / 2).exp() < 1 and A(9).exp() < 10000, "rate bounds")
    s = 1 if no in (4214, 125) else 2
    P = points(data["frame"])
    require(len(P) == 3 and abs(Mat(P).det()) > 0, "frame")
    frame = Mat(P[:s]), Mat(P[s:])
    p = g.periodic(model, points(data["period"]))
    left = p * data["pre"]
    right = p * data["post"] + p[:1]
    raw = left + points(data["excursion"]) + p[data["shift"] :] + right
    path = refine(model, raw, frame, p[0], p[0])
    wide = Yogi(no, widen=True)
    graph_test(no, wide, frame, [p + p[:1], path])
    if no == 670:
        contact_test(model, wide, data, left, p, frame)
    else:
        require(0 < wide.c < A(1) / 2, "switch obstruction")
    prefix_test(no, model, wide, data, p, right, frame)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=CHECKS)
    args = parser.parse_args()
    for no in [args.case] if args.case is not None else CHECKS:
        verify(no)
