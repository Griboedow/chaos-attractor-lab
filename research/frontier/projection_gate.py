"""Case 2298665. Verify an arc of singular inputs pulled back to the period-two chart."""

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/closures"))
from product import A, Chart, Model, col, ctx, exact, norm, op, point, refine, require

SAME = [
    1472,
    1474,
    1475,
    1497,
    1499,
    1500,
    1501,
    1505,
    1506,
    1507,
    1508,
    1509,
    1510,
    1512,
    1513,
    1514,
    1515,
    1516,
    1518,
    1519,
    1520,
    1521,
    1522,
    1523,
    1525,
    1526,
    1527,
    1528,
    1529,
]


def verify():
    # Keep precisely the base chart from the expanding subsystem verification.
    ctx.prec = 220
    data = json.loads((ROOT / "records/product-branches.json").read_text())["2298665"]
    chart = Chart(Model(2298665), data)
    require(chart.period == 2, "Wrong chart")
    gate = json.loads((ROOT / "records/frontier-projection-gate.json").read_text())
    require(len(gate["seeds"]) == 125, "Seed count")
    proposals = gate["seeds"] + [data["base"]] * 641
    plane = ROOT / "results/shape_search_20261121/extension/projection/parity-2298665.json"
    frozen = json.loads(plane.read_text())
    normal = point(frozen["normal"]).transpose()
    cut = exact(frozen["cut"])

    def side(box):
        value = (normal * box)[0, 0] - cut
        require(abs(value) > A("0.0036"), "Unresolved side")
        return int(value > 0)

    # Reproduce the branch balls from Chart.chain at the original 220 bits.
    # Both the short inverse and the long inverse alternate everywhere.
    center, radius = chart.c, chart.radius
    for seed in [None, *data["snap"]]:
        if seed is not None:
            x = refine(chart.model, seed, chart.period, center)
            radius, _ = chart.check(x, chart.period, center, radius)
            center = x
        box = center + chart.B * col([A(0, radius)] * 3)
        require(side(box) == 1 and side(chart.model.evaluate(box, 1)[0]) == 0, "Loop alternation")
    require(len(data["snap"]) == 546, "Loop length")

    # Re-enclose map parameters at the working precision, retaining c, B, Bi and R.
    ctx.prec = 620
    model = chart.model = Model(2298665)
    target = point([0, 0, gate["axis_height"]])
    delta = A(2) ** -210
    require(op(chart.Bi) < 4, "Chart axis scale")
    sides = []
    for i, seed in enumerate(proposals):
        # Zero is the V=2m-X case, not an iterate of F.
        steps = 0 if i == 0 else 2
        x = refine(model, seed, steps, target)
        for _ in range(2):
            y, J = model.evaluate(x, steps)
            x = (x - J.solve(y - target)).mid()
        _, J = model.evaluate(x, steps)
        estimate = op((chart.Bi * J * chart.B).inv()) * delta
        radius = (A("1.01") * estimate + A("1e-130")).upper()
        delta, _ = chart.check(x, steps, target, delta, radius)
        box = x + chart.B * col([A(0, delta)] * 3)
        if not i:
            # Limits along the two meridians with undeformed horizontal direction ±y.
            v, _ = model.evaluate(box, 0)
            z = v[2, 0] / model.S[2, 2]
            length = (1 + z * z).sqrt()
            radial = 1 - model.radius / length
            height = model.radius * z / length - model.warp * radial * radial
            require(2 * model.b * model.S[1, 1] * radial > A("2.80"), "Endpoint separation")
            m, _ = model.mean(box)
            for sign in (-1, 1):
                projection = model.S * col([0, sign * radial, height])
                successor = (box + projection) * model.b + m * (1 - 2 * model.b)
                require(side(successor) == int(sign > 0), "Opposite limits")
        else:
            sides.append(side(model.evaluate(box, 1)[0]))
        sides.append(side(box))
        target = x

    require(
        norm(chart.Bi * (target - chart.c)) + delta < A("3e-10") < chart.radius, "Base inclusion"
    )
    sides.reverse()
    require(len(sides) == 1531 and sum(sides) == 765, "Sign count")
    require(sides[0] == 1 and sides[-1] == 0, "Endpoint sides")
    same = [i for i in range(len(sides) - 1) if sides[i] == sides[i + 1]]
    require(same == SAME, "Unexpected departure pattern")
    print("Case 2298665. Singular input after 1530 regular updates.")
    print("First repeated side at step 1472. All 29 equal-side pairs verified.")


if __name__ == "__main__":
    verify()
