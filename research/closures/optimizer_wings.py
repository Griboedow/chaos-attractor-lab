"""Entropy certificates on the reset sheets of Adamax Cases 847 and 4099."""
import json
from pathlib import Path

from flint import arb as A, arb_mat as Matrix, ctx
import numpy as np

DATA = Path(__file__).resolve().parents[2] / "results/adamax-geometry"
ctx.prec = 128

# Each strip is (time, reflected orientation, sign at left face, lower, upper).
CASES = {
    847: (
        (".18184909", "-.01266914"),
        [["-.97489764", "-.97078355", 0], [".22265351", "-.23995686", 0], [0, 0, 1]],
        ".092", ".0092", ".3485",
        [
            (10, 1, 1, "-.079396", "-.077832"),
            (7, 1, 1, "-.071760", "-.067620"),
            (12, 1, 1, "-.060904", "-.059984"),
            (7, -1, -1, "-.057132", "-.052624"),
            (10, -1, -1, "-.045724", "-.044712"),
            (9, 1, -1, "-.043056", "-.041584"),
            (8, -1, 1, "-.038548", "-.036708"),
            (3, 1, 1, "-.033396", ".030176"),
            (9, -1, 1, ".056764", ".061732"),
            (9, 1, -1, ".067068", ".069184"),
            (10, 1, 1, ".072036", ".073140"),
            (5, -1, 1, ".073876", ".090896"),
        ],
    ),
    4099: (
        ("-.69073188", "-.04092324"),
        [["-.99910242", "-.60097523", 0], [".0423598", "-.79926765", 0], [0, 0, 1]],
        ".039", ".006", ".05089",
        [
            (29, -1, -1, "-.012075", "-.00739"),
            (29, -1, 1, "-.004", ".00442"),
            (12, 1, -1, ".0091", ".03075"),
        ],
    ),
}


def require(condition):
    if not condition:
        raise ValueError("unresolved Adamax crossing")


def column(*entries):
    return Matrix([[s] for s in entries])


def hull(u, v):
    return A(u).union(A(v))


def update(z, params, derivative=True):
    b, c, e = params
    a = 1-b
    x, m, u = z
    M = b*m+a*x
    reset, keep = abs(x)+e, c*u
    if reset > keep:
        U, d = reset, 0
        s = 1 if x > 0 else -1 if x < 0 else hull(-1, 1)
    elif reset < keep:
        U, s, d = keep, 0, c
    else:
        U, s, d = reset.union(keep), hull(-1, 1), hull(0, c)
    if not U > 0:
        return None
    if derivative:
        return Matrix([[1-a/U+M*s/U**2, -b/U, M*d/U**2], [a, b, 0], [s, 0, d]])
    return column(x-M/U, M, U)


def frames(Z, B, initial, params, steps):
    # Floating-point QR proposes coordinates only. All inverses are verified.
    b, c, e = map(float, params)
    a = 1-b
    x, m, u = np.array((Z+B*column(initial, 0, 0)).tolist(), float).ravel()
    T = np.array(B.tolist(), float)
    bases = [B]
    for _ in range(steps):
        M = b*m+a*x
        U = max(c*u, abs(x)+e)
        s = (1 if x > 0 else -1) if abs(x)+e > c*u else 0
        d = 0 if s else c
        J = np.array([[1-a/U+M*s/U**2, -b/U, M*d/U**2], [a, b, 0], [s, 0, d]])
        x, m, u = x-M/U, M, U
        Q = np.linalg.qr((J@T)[:, :2])[0]
        T = np.column_stack([Q, np.cross(*Q.T)])
        bases.append(Matrix(np.round(T, 7).tolist()))
    return [(P, Q, Q.inv()) for P, Q in zip(bases, bases[1:])]


def verify(Z, B, C, R, H, params, strip):
    steps, orientation, sign, lo, hi = strip
    left, right = A(lo), A(hi)
    basis = frames(Z, B, (left+right)/2, params, steps)
    _, c, e = params

    def prove(p, q, l, h, face):
        t0, v0 = (p+q)/2, (l+h)/2
        z = Z+B*column(t0, v0, 0)
        delta = column(hull(p, q)-t0, hull(l, h)-v0)
        J = Matrix([[1, 0], [0, 1], [0, 0]])
        for P, Q, inverse in basis:
            D = update(z+P*J*delta, params)
            z = update(z, params, False)
            if D is None or z is None:
                return False
            J = (inverse*D*P)*J
        t, y, _ = C*(z*orientation-Z)+(C*Q)*J*delta*orientation
        if face:
            return t*sign*(-face) > R
        if abs(t) > R:
            return True
        x, _, u = z+Q*J*delta
        return abs(y) < H and abs(x)+e > c*u

    count = 0
    stack = [(left, right, -H, H, 0), (left, left, -H, H, -1), (right, right, -H, H, 1)]
    while stack:
        p, q, l, h, face = stack.pop()
        count += 1
        if prove(p, q, l, h, face):
            continue
        require(count < 60000 and (q-p > A("1e-10") or h-l > A("1e-10")))
        if (q-p) > (h-l)/5:
            stack.extend([(p, (q+p)/2, l, h, face), ((q+p)/2, q, l, h, face)])
        else:
            stack.extend([(p, q, l, (l+h)/2, face), (p, q, (l+h)/2, h, face)])
    return count


def main():
    packet = json.loads((DATA / "render/analysis.json").read_text())
    for row in packet["runs"]:
        case = row["id"]
        params = [hull(t, str(t)) for t in row["parameters"]]
        z, basis, r, h, lower, strips = CASES[case]
        Z, B = column(*z, 0), Matrix(basis)
        C, R, H = B.inv(), A(r), A(h)
        if case == 4099:
            # optimizer_adamax.py encloses both cycles to this radius.
            orbit = np.load(DATA / "outlier-analysis/cycle.npz")["orbit"]
            for x, m, _ in orbit.tolist():
                for direction in (1, -1):
                    phase = column(A(x, A("5e-6")), A(m, A("5e-6")), 0)
                    t, y, _ = C*(direction*phase-Z)
                    require(abs(t) > R or abs(y) > H)
        total, previous = 0, -R
        for strip in strips:
            left, right = map(A, strip[-2:])
            require(previous < left < right < R)
            previous = right
            total += verify(Z, B, C, R, H, params, strip)
        require(sum((-A(lower)*s[0]).exp() for s in strips) > 1)
        print(case, len(strips), "strips,", total, "boxes, entropy >", lower, flush=True)


if __name__ == "__main__":
    main()
