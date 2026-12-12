"""The four-step transition at infinity for the sparse Sinkhorn map.

The 2048 closed intervals cover 2.018 <= row rate <= 2.020. Tests use exact
rationals and python-flint 0.9.0. See docs/frontier-steps-escape.md.
"""

import sys
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.frontier.steps_graph import box, ident, norm, require

SIGNS = [
    (1, -1, 1),
    (1, 1, -1),
    (-1, -1, 1),
    (1, 1, 1),
    (1, -1, 1),
]


def linear_part(a, b, old, new):
    alpha = a + 1
    rows = [
        [-a, 0, alpha if old[2] > 0 else 0],
        [0, -a, -alpha if old[2] < 0 else 0],
        [0, 0, -b],
    ]
    for j in range(3):
        rows[2][j] += (b + 1) * (
            (rows[0][j] if new[0] > 0 else 0) - (rows[1][j] if new[1] > 0 else 0)
        )
    return rows


def polynomial(a):
    return 81 * a**5 + 9 * a**4 + 181 * a**3 - 281 * a**2 + 100 * a - 100


def factorization():
    """Both determinant formulas have degree at most twelve."""
    I = [[int(i == j) for j in range(3)] for i in range(3)]
    for a in map(Q, range(13)):
        M = I
        for old, new in pairwise(SIGNS):
            B = linear_part(a, Q(9, 10), old, new)
            M = [
                [sum(row[j] * M[j][k] for j in range(3)) for k in range(3)] for row in B
            ]
        x, y, z = [[I[i][j] - M[i][j] for j in range(3)] for i in range(3)]
        det = sum(
            x[i] * (y[(i + 1) % 3] * z[(i + 2) % 3] - y[(i + 2) % 3] * z[(i + 1) % 3])
            for i in range(3)
        )
        expected = -Q(19, 10000) * (a + 1) ** 2 * (9 * a + 10) * polynomial(a)
        require(det == expected, "determinant identity")
    lo = Q(1018413349926847, 10**15)
    require(polynomial(lo) < 0 < polynomial(lo + Q(1, 10**15)), "critical parameter")
    require(polynomial(Q(10184, 10000)) > -Q(8, 1000), "near-critical determinant")


def pieces(a):
    b = A(9) / 10
    matrices = [ident(3)]
    offsets = [Mat([[0], [0], [0]])]
    for old, new in pairwise(SIGNS):
        B = Mat(linear_part(a, b, old, new))
        h = (a + 1) * (A(2 if old[2] > 0 else 1) / 3).log()
        g = (A(7 * (3 if new[0] > 0 else 2)) / (5 * (3 if new[1] > 0 else 4))).log()
        c = (b + 1) * (g + h * (int(new[0] > 0) - int(new[1] > 0)))
        matrices.append(B * matrices[-1])
        offsets.append(B * offsets[-1] + Mat([[h], [h], [c]]))
    return matrices, offsets


def equation(M, q):
    z, y, t = q
    v = Mat([[1], [z], [y]])
    D = M - t * ident(3)
    return D * v, Mat([[D[i, 1], D[i, 2], -v[i, 0]] for i in range(3)])


def affine_correction(M, v, c):
    """Solve (I-M)u + gamma v = c with first coordinate of u equal to zero."""
    D = ident(3) - M
    N = Mat([[v[i, 0], D[i, 1], D[i, 2]] for i in range(3)])
    T = N.mid().inv().mid()
    p = (T * c.mid()).mid()
    factor = norm(ident(3) - T * N)
    require(factor < 1, "affine solve")
    error = norm(T * (N * p - c)) / (1 - factor)
    gamma, z, y = box(p.entries(), error.upper())
    require(A(74) / 100 < gamma < A(76) / 100, "drift")
    return Mat([[0], [z], [y]])


def certify(a, upper):
    paths, offsets = pieces(a)
    M = paths[-1]
    require(sum(M[k, k] for k in range(3)) < -20, "trace")
    q = [A("-0.5014"), A("0.984"), A("1.0036")]
    for _ in range(4):
        f, J = equation(M.mid(), q)
        q = [(x - y).mid() for x, y in zip(q, (J.inv() * f).entries(), strict=True)]
    radius = A(1) / 2000
    X = box(q, radius)
    f, J = equation(M, q)
    T = J.mid().inv().mid()
    require(abs(T.det()) > 0, "preconditioner")
    require(norm(ident(3) - T * equation(M, X)[1]) < A(1) / 100, "contraction")
    require(norm(T * f) < 3 * radius / 5, "center defect")
    z, y, t = X
    require(A(1001 if upper else 998) / 1000 < t < A(1006) / 1000, "multiplier")
    v = Mat([[1], [z], [y]])
    require(norm(v) < 2, "direction norm")
    u = affine_correction(M, v, offsets[-1])
    for U, pattern, c in zip(paths, SIGNS, offsets, strict=True):
        require(norm(U) < 100 and norm(U * u + c) < 2, "phase bounds")
        for sign, value in zip(pattern, (U * v).entries(), strict=True):
            require(sign * value > A(1) / 100, "branch separation")


if __name__ == "__main__":
    factorization()
    ctx.prec = 128
    count = 2048
    for i in range(count):
        # The parameter is row rate minus one.
        certify(A(1018 * count + 2 * i + 1, 1) / (1000 * count), 2 * i >= count)
    print("Verified the exact factorization and", count, "closed parameter intervals.")
