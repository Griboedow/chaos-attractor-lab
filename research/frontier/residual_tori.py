"""Reproduce the singular and symbolic pullbacks near the recorded torus starts."""

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "closures"))
from product import (A, Chart, E, Model, ROOT, TORUS, col, ctx, exact,
                     norm, op, pole_target, require, tube)


def step(model, x):
    if model.number in (409700, 2298665):
        return model.evaluate(x, 1)
    m, H = model.mean(x)
    v = m * 2 - x
    p, K, _, _ = tube(v, model.radius)
    return ((x + p) * model.b + m * (1 - 2*model.b),
            (E + K * (H * 2 - E)) * model.b + H * (1 - 2*model.b))


def block_bound(M, width, remainder):
    return (op(M) * width + remainder).upper()


def archive(number, n, gain):
    """Certify the exact-start neighborhood by forward transport in blocks."""
    ctx.prec = 3640
    model = Model(number)
    require(not model.linked and model.warp == 0 and model.S == E, "Wrong projection")
    record = json.loads((TORUS / "three" / f"case-{number}.json").read_text())
    x = col(list(map(exact, record["initial"])))
    path = []
    width, radius = A(2)**-3500, A(2)**-310
    M, remainder, H, inverse = E, A(0), E, A(1)
    for i in range(n):
        path.append(x)
        y = step(model, x)[0]
        xnext = y.mid()
        with ctx.workprec(510):
            J = step(model, x + col([A(0, radius)] * 3))[1]
            M = J * M
            H = H * J.inv()
            remainder = (op(J)*remainder + norm(y-xnext)).upper()
            r = block_bound(M, width, remainder)
            require(r < radius, f"Archive enclosure {i}")
            if (i+1) % 144 == 0 or i+1 == n:
                width, M, remainder = r, E, A(0)
                inverse, H = (inverse*op(H)).upper(), E
        x = xnext
    require(inverse < A(2)**-gain, "Minimum expansion")
    return path


def local_target(model, chart, loops):
    x = chart.c
    for _ in range(6):
        y, J = model.evaluate(x, 2)
        x = (x - (J - E).solve(y - x)).mid()
    y = model.evaluate(x, 2)[0]
    for v in x, y:
        require(norm(chart.Bi * (v - chart.c)) < chart.radius, "Chart center")
    q = chart.local
    distance = q * norm(chart.Bi * (y - x)) / (1 - q)
    require(op(chart.B) * (distance + 2 * chart.radius * q**loops) < A(2)**-640,
            "Local repetitions")
    return x


def proposal(model, x, target):
    for _ in range(18):
        y, J = step(model, x)
        if norm(y-target) < A(2)**-970:
            return x
        x = (x - J.solve(y-target)).mid()
    raise ArithmeticError("Newton proposal")


def pullback(model, path, target):
    width, radius = A(2)**-640, A(2)**-310
    M, remainder = E, A(0)
    for i, seed in enumerate(reversed(path), 1):
        x = proposal(model, seed, target)
        value = step(model, x)[0]
        with ctx.workprec(510):
            L = step(model, x + col([A(0, radius)] * 3))[1].inv()
            M = L * M
            remainder = (op(L) * (remainder + norm(value-target))).upper()
            r = block_bound(M, width, remainder)
            require(r < radius, f"Inverse enclosure {i}")
            if i % 144 == 0 or i == len(path):
                width, M, remainder = r, E, A(0)
        target = x
    return norm(target - path[0]), width


def check(number, n, bits, gain):
    path = archive(number, n, gain)
    ctx.prec = 1040
    model = Model(number)
    row = json.loads((ROOT / "records/product-branches.json").read_text())[str(number)]
    chart = Chart(model, row)
    require(chart.period == 2, "Period")
    chart.chain(row["snap"])
    chart.chain(row["pole"], pole_target(model, row["singular"]))
    target = local_target(model, chart, 3000)
    distance, width = pullback(model, path, target)
    require(A(2)**(-bits-1) < distance-width and distance+width < A(2)**-bits,
            "Archive distance")
    print(f"Case {number}, minimum gain above 2^{gain} at {n}, base at {n + 6000}, pole at {n + 6000 + 2*(len(row['pole'])-1)}, "
          f"distance between 2^-{bits+1} and 2^-{bits}")


def deformation(number, n, digits, loops, bits):
    # The guide is disposable. Each downward rounding is specified explicitly
    # to avoid dependence on processor or Arb midpoint rounding conventions.
    folder = TORUS.parent / "extension/projection/cases"
    row = json.loads((folder / f"case-{number}.json").read_text())
    ctx.prec = digits + 100
    model = Model(number)
    x = col(list(map(exact, row["initial"])))
    path = []
    scale = A(2)**digits
    for _ in range(n):
        path.append(x)
        y = model.evaluate(x, 1)[0]
        x = col([A((v*scale).floor().unique_fmpz())/scale for v in y.entries()])

    ctx.prec = 220
    data = json.loads((ROOT / "records/product-branches.json").read_text())[str(number)]
    chart = Chart(Model(number), data)
    require(chart.period == 2, "Period")
    chart.chain(data["snap"])
    if number == 2298665:
        from projection_gate import verify
        verify()
        escape = 1530
    else:
        chart.chain(data["pole"], pole_target(chart.model, data["singular"]))
        escape = 2*(len(data["pole"])-1)
    ctx.prec = 1040
    model = Model(number)
    target = local_target(model, chart, loops)
    distance, width = pullback(model, path, target)
    require(A(2)**(-bits-1) < distance-width and distance+width < A(2)**-bits,
            "Deformation distance")
    print(f"Case {number}, base at {n + 2*loops}, pole at {n + 2*loops + escape}, "
          f"distance between 2^-{bits+1} and 2^-{bits}")


if __name__ == "__main__":
    check(6616162, 7677, 187, 104)
    check(6583985, 7363, 214, 109)
    deformation(409700, 15369, 478, 10500, 348)
    deformation(2298665, 30823, 587, 17000, 200)
