"""Finite-time singular boundaries near two exact archived torus starts."""

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/closures"))
from product import A, E, Mat, Model, col, ctx, norm, op, point, require, tube

T = Mat([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
SHIFT = point([1, 0, 0])


def event(model, x, start, n):
    y, P = model.evaluate(x, n)
    v, J = model.evaluate(y, 0)
    D = J * P
    if not model.linked:
        G = col([v[0, 0], v[1, 0], x[2, 0] - start[2, 0]])
        H = Mat(D.tolist()[:2] + [[0, 0, 1]])
        # Opposite limiting horizontal directions around the axis.
        gap = 2 * model.b * (1 - model.radius / (1 + v[2, 0] ** 2).sqrt())
        return G, H, gap
    p, _, a, g = tube(v, model.radius)
    q, _, b, h = tube(T * (v - SHIFT), model.radius)
    G = col([a - b, x[1, 0] - start[1, 0], x[2, 0] - start[2, 0]])
    H = Mat(((g - h * T) * D).tolist() + [[0, 1, 0], [0, 0, 1]])
    diff = (p - SHIFT - T * q) * model.b
    gap = sum(v * v for v in diff.entries()).sqrt()
    return G, H, gap


def growth(model, start, n):
    # A centered mean-value step limits interval wrapping. Accumulate the
    # determinant separately to avoid cancellation at high condition numbers.
    x = start + col([A(0, A(2) ** -3200)] * 3)
    P = E
    determinant = A(1)
    for _ in range(n):
        _, J = model.evaluate(x, 1)
        mid = x.mid()
        x = model.evaluate(mid, 1)[0] + J * (x - mid)
        P = J * P
        determinant *= J.det()
    require(not determinant.contains(0), "Unresolved determinant")
    entries = max(abs(v).lower() for v in P.entries())
    minors = max(
        abs(P[i, j] * P[k, l] - P[i, l] * P[k, j]).lower()
        for i in range(3)
        for k in range(i)
        for j in range(3)
        for l in range(j)
    )
    k1, k2, k3, k4 = (781, 253, -1012, 23) if model.linked else (403, 135, -277, 262)
    require(entries > A(2) ** k1, "First singular value")
    require(minors / op(P) > A(2) ** k2, "Second singular value")
    require(abs(determinant) / minors < A(2) ** k3, "Third singular value")
    require(abs(determinant) > A(2) ** k4, "Volume expansion")


def check(case, coeff, n, d):
    model = Model(case)
    path = ROOT / f"results/shape_search_20261121/projection/case-{case}.json"
    start = point(json.loads(path.read_text())["initial"])
    require(
        start == point([0.31700000166893005, -0.210999995470047, 0.4189999997615814]),
        "Archived start",
    )
    require(
        model.linked == (case == 1291273) and model.mix == 0 and model.warp == 0 and model.S == E,
        "Map family",
    )
    require(len(coeff) == (1 if model.linked else 2), "Coordinate count")
    q = col([A(int(v)) / (1 << 3100) for v in coeff] + start.entries()[len(coeff) :])
    R = A(2) ** -2200
    dist = norm(q - start)
    lower = sum(v * v for v in (q - start).entries()).sqrt()
    require(A(2) ** (-d - 1) < lower - R and dist + R < A(2) ** -d, "Distance to start")
    value, H, _ = event(model, q, start, n)
    W = H.mid().inv().mid()
    _, M, gap = event(model, q + col([A(0, R)] * 3), start, n)
    require(gap > A("1.21" if model.linked else "1.91"), "Opposite limits")
    require(op(W) < 22, "Preconditioner norm")
    require(op(E - W * M) < A(".25"), "Derivative variation")
    require(norm(W * value) + op(W) * A(2) ** -2250 < R / 4, "Center residual")
    growth(model, start, n + 1)
    print("Case", case, "verified. Boundary at step", n, "within radius 2^-" + str(d), flush=True)


def main():
    ctx.prec = 4200
    record = json.loads((ROOT / "records/frontier-projection-starts.json").read_text())
    check(394727, record["394727"], 1123, 133)
    check(1291273, record["1291273"], 999, 785)


if __name__ == "__main__":
    main()
