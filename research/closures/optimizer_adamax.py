"""Rigorous Case 4099 basin replay. Python 3.12, python-flint 0.9, NumPy, SciPy."""
from hashlib import sha256
import json
from pathlib import Path

from flint import arb as A, arb_mat as Matrix, ctx
import numpy as np
from scipy.stats import qmc

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "results/adamax-geometry"
INPUT_SHA = "82bb1c37c840b7bd297fe1f5c469474c165ae374f3769240a36fd44e73235994"
R = "1e-6"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def column(*entries):
    return Matrix([[s] for s in entries])


def norm(matrix):
    # Check every row. Upper endpoints alone need not be totally ordered
    # after rounding the sums, so take their certified upper endpoints too.
    return max(sum(abs(matrix[i, j]).upper() for j in range(matrix.ncols())).upper()
               for i in range(matrix.nrows()))


def frame(product):
    # Only a coordinate proposal. The inverse and all bounds use Arb.
    raw = np.array(product.tolist(), float)
    q = np.linalg.qr(raw[:, ::-1])[0]
    return Matrix(np.round(q[:, ::-1], 7).tolist())


def prove_cycles(parameters, archive):
    b, c, e = parameters
    a = 1 - b

    def jac(x, m, u):
        M = b*m + a*x
        reset, keep = abs(x) + e, c*u
        if reset > keep and abs(x) > 0:
            s, d, U = 1 if x > 0 else -1, 0, reset
        elif reset < keep:
            s, d, U = 0, c, keep
        else:
            raise ValueError("unresolved Adamax branch")
        require(U > 0 and abs(reset-keep) > A("0.0001"), "branch margin")
        return Matrix([[1-a/U+M*s/U**2, -b/U, M*d/U**2], [a, b, 0], [s, 0, d]])

    B = Matrix([[0, "-.24535722", "-.43427209"],
                [0, "-.47149213", "-.32959591"],
                [1, "-.84705077", "-.83831634"]])
    Z = column(".6676113943185321", ".03448240294376897", ".7157902850043487")
    C = B.inv()
    H = column(*([A(0, A(R))]*3))
    center, basis = Z, B
    L = Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    phases = []
    for i in range(68):
        box = center + basis*L*H
        require(norm(box-column(*archive[i].tolist())) < A("0.000005"), "phase enclosure")
        phases.append(box)
        new_basis = frame(jac(*center)*basis) if i < 67 else B
        L = (new_basis.inv()*jac(*box)*basis)*L
        x, m, u = center
        M = b*m + a*x
        U = abs(x)+e if abs(x)+e > c*u else c*u
        center = column(x-M/U, M, U)
        basis = new_basis
    require(norm(C*(center-Z)) < A("1e-12"), "return displacement")
    require(norm(L) < A(".9"), "contraction")
    phases += [column(-x, -m, u) for x, m, u in phases]
    for i, current in enumerate(phases):
        for other in phases[:i]:
            require(any(not a.overlaps(b) for a, b in zip(current, other)), "phase overlap")
    return Z, C, phases


def replay():
    protocol = json.loads((DATA / "approach/protocol.json").read_text())
    rows = json.loads((DATA / "outlier-analysis/analysis.json").read_text())["runs"]
    indices = sorted({row["index"] for row in rows if row["kind"] == "far_endpoint"})
    entries = json.loads((ROOT / "records/optimizer-adamax-entries.json").read_text())
    require(len(indices) == 436 and indices == sorted(map(int, entries)), "outlier indices")
    lo, hi = np.array(protocol["box_bounds"][1])
    points = qmc.Sobol(3, scramble=True, seed=protocol["seed"]).random_base2(15)
    coordinates = (lo + points*(hi-lo))[indices]
    require(sha256(coordinates.astype("<f8").tobytes()).hexdigest() == INPUT_SHA,
            "Sobol input mismatch. Use SciPy 1.17.0 for the replay.")
    return zip(indices, coordinates, [entries[str(i)] for i in indices], strict=True)


def check_basin(index, point, steps, Z, C, phases, parameters):
    count = abs(steps) if steps else 16384
    with ctx.workprec(count + 1024):
        b, c, e = parameters
        a = 1 - b
        x, m, u = map(A, point.tolist())
        for n in range(1, count+1):
            m = b*m + a*x
            p, q = abs(x)+e, c*u
            if p > q:
                u = p
            elif p < q:
                u = q
            else:
                raise ValueError(("unresolved replay", index, n))
            x -= m/u
            if not steps:
                with ctx.workprec(88):
                    xyz = (x+0, m+0, u+0)
                    gap = A(".05" if n == 2048 else ".0005")
                    # Each certified phase box contains the corresponding true phase.
                    for X, M, U in phases:
                        require(abs(xyz[0]-X) > gap or abs(xyz[1]-M) > gap or abs(xyz[2]-U) > gap,
                                ("insufficient separation", index, n))
        if steps:
            if steps < 0:
                x, m = -x, -m
            require(norm(C*(column(x, m, u)-Z)) < A(R), ("no basin entry", index))


def main():
    ctx.prec = 256
    packet = np.load(DATA / "outlier-analysis/cycle.npz")
    parameters = list(map(A, packet["parameters"].tolist()))
    require(parameters == list(map(A, [.9, .5, 5e-6])), "parameters")
    Z, C, phases = prove_cycles(parameters, packet["orbit"])
    print("Two attracting 68-cycles. All 136 phase boxes are disjoint.", flush=True)
    found, reflected, separate = 0, 0, []
    for index, point, steps in replay():
        check_basin(index, point, steps, Z, C, phases, parameters)
        found += steps > 0
        reflected += steps < 0
        if not steps:
            separate.append(index)
    print("Direct and reflected basins", found, reflected)
    print("Outside both cycle neighborhoods through step 16384", separate)


if __name__ == "__main__":
    main()
