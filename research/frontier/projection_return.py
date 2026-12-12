"""Check the directed zonotope trap and mixed-index cycles of posterior circle Case 29."""

import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/closures"))
from product import A, E, Mat, Model, diag, col, ctx, exact, norm, op, point, require

# Period, steps to the trap, numerical seed, three disjoint multiplier brackets.
CYCLES = [
    (
        50,
        0,
        [0.7568552146917711, 0.28263242849696063, 0.5452332920674166],
        (-3, -2, "-0.01", "0.01", "0.3", "0.4"),
    ),
    (
        62,
        6,
        [0.8820985057150421, 0.14600756450864577, 0.44561470835690237],
        ("-0.01", "0.01", "0.1", "0.2", 18, 19),
    ),
    (
        74,
        0,
        [0.5932434069624872, 0.28770338597201545, 0.6760440812679234],
        (-7, -6, "-0.01", "0.01", "0.05", "0.07"),
    ),
    (
        86,
        0,
        [0.587067347722157, 0.2714843422149719, 0.7024409440049582],
        ("-0.01", "0.01", 2, 3, 14, 15),
    ),
    (
        86,
        6,
        [0.8790253749404995, 0.15729216748906086, 0.4424491162385672],
        ("-0.01", "-0.001", "-0.0001", "0.0001", 65, 66),
    ),
    (
        98,
        0,
        [0.6333933157448759, 0.2952389748652803, 0.6409077771942503],
        ("-0.01", "0.01", "0.1", "0.2", 48, 49),
    ),
    (
        100,
        0,
        [0.6787516645578258, 0.2084319821675411, 0.7135491111929362],
        (-8, -7, "-0.8", "-0.6", "-0.01", "0.01"),
    ),
    (
        110,
        0,
        [0.5977520475073014, 0.26524776021448143, 0.7071502741484402],
        (-3, -2, "-0.01", "0.01", 68, 69),
    ),
    (
        112,
        0,
        [0.6741256257389066, 0.2537177252379679, 0.6630433838898069],
        ("-0.001", "0.001", "0.01", "0.02", 79, 80),
    ),
]


def certify(model, n, _delay, seed, bounds):
    x = point(seed)
    for _ in range(5 if bounds else 6):
        value, J = model.evaluate(x, n)
        x = (x - (J - E).solve(value - x)).mid()
    radius = A(2) ** -450
    require(norm(x - point(seed)) + radius < A("1e-8"), "Base admission")
    value, J = model.evaluate(x, n)
    W = (J - E).inv().mid()
    error = norm(W * (value - x))
    require(error < radius / 4, "Center residual")
    domain = x + col([A(0, radius)] * 3)
    _, M = model.evaluate(domain, n)
    require(op(E - W * (M - E)) < A(".25"), "Derivative variation")
    for k in range(1, n):
        if n % k == 0:
            y, _ = model.evaluate(domain, k)
            require(any(abs(v) > A("1e-8") for v in (y - domain).entries()), "Proper period")
    if bounds:
        t = [(E * A(h) - M).det() for h in bounds]
        for j in range(3):
            require(t[2 * j] * t[2 * j + 1] < 0, "Multiplier bracket")
    else:
        # Rouché on the unit circle, with the quadratic term dominant.
        tr = sum(M[i, i] for i in range(3))
        b = sum(M[i, i] * M[j, j] - M[i, j] * M[j, i] for i in range(3) for j in range(i))
        require(abs(tr) > 1 + abs(b) + abs(M.det()), "Two stable multipliers")
    require(not M.det().contains(0), "Local diffeomorphism")
    if model.number == 29 and n == 50:
        for k, sign in ((1, 1), (15, -1)):
            y, _ = model.evaluate(domain, k)
            require(sign * model.evaluate(y, 1)[1].det() > 0, "Orientation of odd lobe")
            for j in (k - 1, k):
                z = domain if j == 0 else model.evaluate(domain, j)[0]
                require(sign * model.evaluate(z, 2)[1].det() < 0, "Orientation of square map")
    print("Period", n, "multipliers verified", flush=True)
    return domain


def bits(v):
    return str(struct.unpack(">Q", struct.pack(">d", v))[0])


ENTRY_STEPS = [
    58,
    36,
    46,
    35,
    53,
    30,
    47,
    48,
    43,
    41,
    41,
    19,
    30,
    70,
    58,
    46,
    46,
    36,
    53,
    30,
    32,
    48,
    24,
    28,
    24,
    20,
    24,
    71,
    55,
    30,
    32,
    49,
    47,
]


def inlet(model, p, t):
    """Enclose the image of the input cube using a centered derivative and remainder."""
    x = point(p)
    B = diag([A(2) ** -36] * 3)

    def hull(B):
        return col([A(0, sum(v.abs_upper() for v in row).upper()) for row in B.tolist()])

    for _ in range(t):
        d = hull(B)
        y, _ = model.evaluate(x, 1)
        _, H = model.evaluate(x + d, 1)
        J = H.mid()
        R = y - y.mid() + (H - J) * d
        W = diag([v.abs_upper() for v in R.entries()])
        B = Mat([a + b for a, b in zip((J * B).tolist(), W.tolist(), strict=True)])
        x = y.mid()
    out = [float(q.mid()) for q in x.entries()]
    require(norm(x + hull(B) - point(out)) < A(2) ** -17, "Inlet enclosure")
    return out


def main():
    ctx.prec = 1200
    model = Model(29)
    archive = ROOT / "results/soft-constellations/runs/soft-constellation-long01/report.json"
    study = next(row for row in json.loads(archive.read_text())["cases"] if row["id"] == 29)
    data = json.loads((ROOT / "records/portrait-equations.json").read_text())["equations"][
        "soft-constellations"
    ]
    packet = json.loads(data["exact"].split("```json")[1].split("```")[0])
    params = packet["Case 29"]
    sites = params["sites_xyz"]
    require(
        [params["beta"], params["tau"]] == [float.fromhex(s) for s in study["parameter_hex"]],
        "Parameters",
    )
    require(
        len(sites) == len(model.sites) == 4
        and exact(params["beta"]) == model.b
        and model.inv.contains(1 / exact(params["tau"])),
        "Archived coefficients",
    )
    for s, q in zip(sites, model.sites, strict=True):
        require(all(exact(v) == w for v, w in zip(s, q.entries(), strict=True)), "Archived points")
    q = packet["shared_initial_xyz"]
    require(q == [0.317, -0.211, 0.419], "Archived initial point")
    m, _ = model.evaluate(point(q), 98)
    start = [float(v.mid()) for v in m.entries()]
    require(norm(m - point(start)) < A(2) ** -40, "Initial admission")
    for item in CYCLES:
        certify(model, *item)
    targets = [(lag, p) for _, lag, p, _ in CYCLES]
    tests = [(lag, [*p, 2**-16]) for lag, p in targets]
    archive = ROOT / "results/soft-constellations/runs/soft-constellation-cohort01/report.json"
    cohort = json.loads(archive.read_text())["starts"]
    require(len(cohort) == 33 and cohort[0] == q, "Registered starts")
    for p, t in zip(cohort, ENTRY_STEPS, strict=True):
        tests.append((0, [*inlet(model, p, t), 2**-17]))
    arr = [params["beta"], params["tau"], *sum(sites, []), *start]
    payload = " ".join(map(bits, arr)) + "\n" + str(len(tests)) + "\n"
    for lag, test in tests:
        payload += str(lag) + " " + " ".join(map(bits, test)) + "\n"
    with tempfile.TemporaryDirectory() as folder:
        binary = Path(folder) / "verify"
        subprocess.run(
            [
                "g++",
                "-std=c++20",
                "-O3",
                "-ffp-contract=off",
                "-fno-fast-math",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(binary),
            ],
            check=True,
        )
        subprocess.run([binary], input=payload, text=True, check=True)


if __name__ == "__main__":
    main()
