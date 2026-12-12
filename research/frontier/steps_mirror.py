"""A second four-cycle branch from infinity in the sparse Sinkhorn map.

Run with Python 3.12 and python-flint 0.9.0. All bound checks use Arb
intervals. See docs/frontier-steps-mirror.md.
"""

import sys
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.frontier.steps_graph import box, ident, norm, require

# Sign of the old y and the new x, z respectively.
SIGNS = [(-1, 1, 1), (1, -1, -1), (-1, 1, 1), (-1, -1, 1)]


def soft(v, s, sign, left, right):
    """s log(left + right exp(v/s)) and derivatives in v and s, including s=0."""
    require(sign * v > 0, "phase")
    k = abs(v)
    c = A(right if sign > 0 else left)
    t = A(left if sign > 0 else right) / c

    def endpoint(magnitude, scale):
        # The first interval can reach zero. The parameter domain is s >= 0.
        if not scale > 0:
            return A(0), A(0)
        w = magnitude / scale
        u = t * (-w).exp()
        return u, (1 + u).log() + w * u / (1 + u)

    lo, lp = endpoint(k.upper(), s.lower())
    hi, hp = endpoint(k.lower(), s.upper())
    u = lo.union(hi)
    return (
        (v if sign > 0 else 0) + s * (c.log() + (1 + u).log()),
        (1 if sign > 0 else u) / (1 + u),
        c.log() + lp.union(hp),
    )


def return_map(q, s):
    x, y, a = q
    z = A(1)
    alpha, b, beta = 1 + a, A(9) / 10, A(19) / 10
    # Derivative columns are initial x,z,y and parameters a,s in that order.
    J = Mat([[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 1, 0, 0]])
    for sy, sx, sz in SIGNS:
        F, H, B = soft(y, s, sy, 2, 4)
        F -= s * A(6).log()
        B -= A(6).log()
        R = Mat([[-a, 0, alpha * H], [0, -a, alpha * (H - 1)], [0, 0, 1]]) * J + Mat(
            [
                [0, 0, 0, F - x, alpha * B],
                [0, 0, 0, F - y - z, alpha * B],
                [0, 0, 0, 0, 0],
            ]
        )
        x, z = -a * x + alpha * F, -a * z + alpha * (F - y)
        L, P, E = soft(x, s, sx, 2, 3)
        T, Q, D = soft(z, s, sz, 4, 3)
        C = (A(7) / 5).log()
        J = Mat([[1, 0, 0], [0, 1, 0], [beta * P, -beta * Q, -b]]) * R + Mat(
            [[0] * 5, [0] * 5, [0, 0, 0, 0, beta * (C + E - D)]]
        )
        y = -b * y + beta * (L - T + s * C)
    M = Mat([r[:3] for r in J.tolist()])
    D = M - ident(3)
    N = Mat([[D[i, 0], D[i, 2], J[i, 3]] for i in range(3)])
    f = Mat([[x - q[0]], [z - 1], [y - q[1]]])
    return f, N, Mat([[J[i, 4]] for i in range(3)]), M


def verify():
    count = 32768
    radius = A(1) / 2500000
    prev = None
    for i in range(count):
        s = A(17 * (2 * i + 1), 17) / (4000 * count)
        q = [A("-0.5014"), A("-0.9837"), A("1.01841")] if prev is None else prev
        for _ in range(3):
            f, N, _, _ = return_map(q, s.mid())
            q = [
                (x - y).mid()
                for x, y in zip(q, (N.mid().inv() * f).entries(), strict=True)
            ]
        X = box(q, radius)
        f, N, _, _ = return_map(q, s.mid())
        T = N.mid().inv().mid()
        _, J, L, M = return_map(X, s)
        k = norm(ident(3) - T * J)
        require(k < A(1) / 10, ("contraction", i, k))
        require(norm(T * f) + norm(T * L) * s.rad() < radius / 5, ("residual", i))
        require(J.det() < 0 and sum(M[j, j] for j in range(3)) < -20, ("spectrum", i))
        # Enclose -J^-1 L using the same preconditioner.
        center = -(T * L).mid()
        err = (norm(center + T * L) + k * norm(center)) / (1 - k)
        slope = center[2, 0] + A(0, err.upper())
        require(A(1) / 200 < slope < 1, ("slope", i, slope))
        require(A("1.0184") < X[2] < A("1.021") and X[0] < 0, ("branch", i))
        if prev is not None:
            require(
                all(abs(x - y) < radius / 3 for x, y in zip(q, prev, strict=True)),
                ("join", i),
            )
        prev = q
    require(X[2] > A("1.020"), "endpoint")
    print("Verified the reflected four-cycle branch on", count, "closed intervals.")


if __name__ == "__main__":
    ctx.prec = 128
    verify()
