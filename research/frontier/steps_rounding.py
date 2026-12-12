"""Excluded Cantor sets inside single rounding cells of four RK starts.

Run with Python 3.12 and python-flint 0.9.0. All decisive tests use Arb
intervals or integers. See docs/frontier-steps-rounding.md.
"""

import argparse
import itertools
import json
import sys
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.frontier import steps_graph as g
from research.frontier.steps_graph import (
    Controller,
    Linear,
    abmat,
    box,
    delta,
    dyadic,
    norm,
    points,
    require,
)

# Archive steps, splice position, source loop, terminal base copies,
# initial weight exponent, signed proposal displacement exponent.
SETTINGS = {
    (381, False): (1518, 90, 8, 14, 121, 167),
    (381, True): (1727, 76, 5, 14, 199, 250),
    (883, False): (878, 0, 0, 10, 240, 280),
    (883, True): (1118, 14, 0, 10, 295, 346),
    (448, False): (1344, 31, 0, 20, 78, -124),
    (448, True): (1329, 3, 0, 20, 78, 123),
    (335, False): (6787, 0, 0, 28, 78, 120),
    (335, True): (8812, 67, 0, 28, 96, -154),
}
DIMENSION = {381: 485, 883: 549, 335: 598, 448: 406}  # units of 1/10000
EPS = A(2) ** -72
RADIUS = A(2) ** -46
WEIGHT = 1 << 15


def joined_product(matrices, chunk):
    """Enclose the ordered matrix product by a balanced reduction."""
    products = []
    for i in range(0, len(matrices), chunk):
        value = g.ident(3)
        for J in matrices[i : i + chunk]:
            value = J * value
        products.append(value)
    while len(products) > 1:
        pairs = [a * b for a, b in zip(products[1::2], products[::2])]
        if len(products) % 2:
            pairs.append(products[-1])
        products = pairs
    return products[0]


def dimension(no, m, frame, paths):
    T = g.scatter(*frame)
    inverse = T.inv()
    lipschitz = []
    for p in paths:
        matrices = [m.step(box(u, g.radius))[1] for u in p[:-1]]
        bounds = [norm(T * joined_product(matrices, k) * inverse) for k in (1, 2, 4, 8)]
        lipschitz.append(max(A(2), min(bounds)))
    s = A(DIMENSION[no]) / 10000
    total = sum((-s * L.log()).exp() for L in lipschitz)
    require(total > 1, ("dimension", total))
    print("Dimension bound", float(s), "sum", float(total), flush=True)


def refine(m, frame, x, start, end, epsilon=EPS):
    """Preliminary center refinement. Only subsequent weighted tests matter."""
    for _ in range(13):
        seq = [m.step(t) for t in x[:-1]]
        r = g.residual(x, seq, frame, start)
        r[1] = frame[1] * delta(x[-1], end)
        e = max(max(map(norm, r[:2])), max(map(norm, r[2:])) * WEIGHT)
        if e < epsilon / 256:
            return x
        x = Linear(seq, frame).correct(x, r)
    raise ValueError("prefix refinement")


def check_prefix(m, x, start, base, frame, S0, i, k, epsilon=EPS, divisor=8, reserve=4):
    """Check all weighted equations and bound the possible initial error."""
    S, U = frame
    g.W = WEIGHT
    weights = [A(2) ** max(0, ((i - t) * k) // i) for t in range(len(x))]
    ratios = [v / u for u, v in itertools.pairwise(weights)]
    require(weights[-1] == 1, "terminal weight")
    allowance = epsilon * A(2) ** (-k - reserve)
    require(
        weights[0] * (norm(S0 * delta(x[0], start)) + allowance) < epsilon / divisor,
        "prescribed initial coordinates",
    )
    for projection in (S, U):
        require(
            norm(projection * delta(x[-1], base[0])) < epsilon / divisor, "base join"
        )
    seq = [m.step(u) for u in x[:-1]]
    require(
        all(
            norm(delta(v, f)) * WEIGHT * w < epsilon / divisor
            for v, w, (f, _) in zip(x[1:], weights[1:], seq, strict=True)
        ),
        "weighted defect",
    )
    # Work in scaled deviation coordinates w_t * (state_t - center_t).
    scaled = [(f, J * a) for (f, J), a in zip(seq, ratios, strict=True)]
    L = Linear(scaled, (S0, U))
    # There is no preceding path. The next one reads only S at the end.
    L.frame = (S, Mat([[0, 0, 0]] * U.nrows()))
    g.chunk = len(x)
    mags, gain = L.bounds()
    require(gain < A(1) / 5, ("transfer", gain))
    require(max(map(norm, mags)) * epsilon < RADIUS, "weighted tube width")
    variation = max(
        norm(abmat(m.step(box(u, RADIUS / w))[1] * a - J) * v) * WEIGHT
        for u, w, a, J, v in zip(
            x[:-1], weights[:-1], ratios, L.jac, mags[:-1], strict=True
        )
    )
    require(variation < A(1) / 8, ("weighted derivative", variation))
    err = norm(mags[0]) * epsilon / weights[0]
    return err, gain, variation


def verify(no, decimal):
    row, model, (S, U), paths = g.verify_case(no, decimal)
    dimension(no, model, (S, U), paths)
    # Reuse exactly the verified base centers at successively smaller radii.
    base = paths[0]
    require(g.eps > EPS, "base scale")
    require(
        all(
            norm(delta(model.step(u)[0], v)) * g.W < EPS / 8
            for u, v in itertools.pairwise(base)
        ),
        "smallest base defect",
    )
    i, j, source, repeat, k, shift = SETTINGS[no, decimal]
    data = json.loads(
        (ROOT / f"records/frontier-steps-{no}.json").read_text(encoding="utf-8")
    )
    ctx.prec = 480
    g.W, g.eps = WEIGHT, EPS
    m = Controller(row, 3 if no in (381, 883) else 5, decimal)
    start = list(map(dyadic, row["start"]))
    require(all(abs(v) > A(1) / 64 for v in start), "binary64 spacing")
    start[2] = start[2].exp()
    p = g.periodic(m, points(data["period"]))
    x = []
    u = [v.mid() for v in start]
    for _ in range(i):
        x.append(u)
        u = [v.mid() for v in m.step(u)[0]]
    tail = p if source == 0 else points(data["paths"][source - 1]["states"])
    x += tail[j:] + p * repeat + p[:1]
    S0 = Mat([[1, 0, 0], [0, 1, 0]])
    x = refine(m, (S0, U), x, start, p[0])
    err, gain, variation = check_prefix(m, x, start, base, (S, U), S0, i, k)
    proposal = x[0][2] + A(0, err)
    require(proposal > 1 and start[2] > 1, "log coordinate")
    displacement = (proposal - start[2]) * (1 if shift > 0 else -1)
    require(A(1) / 2 < displacement * (A(2) ** abs(shift)) < 1, "displacement")
    print(
        "Case",
        no,
        "decimal" if decimal else "binary64",
        "prefix length",
        len(x) - 1,
        "signed exponent",
        shift,
        "transfer and variation",
        float(gain),
        float(variation),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=DIMENSION, help="Verify one case")
    parser.add_argument(
        "--safety", choices=("binary64", "decimal"), help="Verify one safety convention"
    )
    args = parser.parse_args()
    for no in [args.case] if args.case is not None else DIMENSION:
        for dec in (
            (False, True) if args.safety is None else (args.safety == "decimal",)
        ):
            verify(no, dec)
