"""Threshold-access certificates for the four adaptive Runge–Kutta portraits.

Read docs/step-closures.md before interpreting these certificates.
All acceptance tests use outward-rounded Arb balls. The records only
supply numerical starting guesses for the semi-infinite histories.
"""

import json
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]


def exact(x):
    p, q = x.as_integer_ratio()
    return A(p) / q


def require(test, msg):
    if not test:
        raise ValueError(msg)


def lift(x):
    return x if isinstance(x, D) else D(x)


class D:
    """Value and three partial derivatives, enclosed on boxes.

    For abs and max at nonsmooth points the derivative interval contains
    every active branch. This bounds slopes along every line segment.
    """

    def __init__(self, x, d=(0, 0, 0)):
        self.x = A(x)
        self.d = tuple(A(y) for y in d)

    def __add__(self, y):
        y = lift(y)
        return D(self.x + y.x, [a + b for a, b in zip(self.d, y.d)])

    __radd__ = __add__

    def __neg__(self):
        return D(-self.x, [-a for a in self.d])

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = lift(y)
        return D(self.x * y.x, [self.x * b + y.x * a for a, b in zip(self.d, y.d)])

    __rmul__ = __mul__

    def __pow__(self, r):
        v = self.x**r
        return D(v, [v * r * a / self.x for a in self.d])

    def __truediv__(self, y):
        return self * lift(y) ** (-1)

    def __abs__(self):
        if self.x > 0:
            return self
        if self.x < 0:
            return -self
        return D(abs(self.x), [a.union(-a) for a in self.d])

    def maximum(self, y):
        if self.x > y.x:
            return self
        if self.x < y.x:
            return y
        return D(self.x.max(y.x), [a.union(b) for a, b in zip(self.d, y.d)])


def variables(point, r):
    return [
        D(x + A(0, r), [int(j == i) for j in range(3)]) for i, x in enumerate(point)
    ]


def mul(y):
    q, p = y
    return p, -q - 2 * z * p


def pol(y, h, coeff):
    out = []
    for c in coeff[::-1]:
        if not out:
            out = [x * c for x in y]
        else:
            out = [x * c + t * h for x, t in zip(y, mul(out))]
    return out


def err(e, y, v):
    a, b = [p / (1 + abs(q).maximum(abs(r)) * rho) for p, q, r in zip(e, y, v)]
    return (a * a + b * b) / 2


def trial(y, h):
    R = pol(y, h, Rc)
    E = pol(y, h, Ec)
    return R, err(E, y, R)


def step(x):
    q, p, h = x
    y = [q, p]
    v, w = trial(y, h)
    if w.x < 1:
        factor = w**power * sigma
        require(factor.x < 10, "growth cap")
        return v + [h * factor]
    require(w.x > 1, "threshold")
    factor = w**power * sigma
    require(factor.x > eta, "shrink cap")
    t = h * factor
    v, ew = trial(y, t)
    require(ew.x < 1, "extra rejection")
    g = ew**power * sigma
    if g.x > 1:
        return v + [t]
    require(g.x < 1, "cap")
    return v + [t * g]


def exclude(X):
    """Rule out any other accepted size via scaled error at the inverse.

    If t is the ratio of the candidate size to the terminal size s,
    then y_pre = nums/den and E(ts A)y_pre / t**c = en/den. Use a
    recentered polynomial on each interval to limit cancellation.
    """
    from flint import arb_poly as P

    q, p, s = [x + A(0, A("1e-13")) for x in X]
    V = pol([q, p], s, Rc)
    a, b = pol([P([1]), P([0])], P([0, s]), Rc)
    b = -b
    den = a * a - 2 * z * a * b + b * b
    nums = [(a - 2 * z * b) * x - b * u for x, u in zip(V, mul(V))]
    en = pol(nums, P([0, s]), Ec[c:])
    for _ in range(c):
        en = [u * s for u in mul(en)]

    def check(lo, hi):
        mid = (lo + hi) / 2
        interval = A(0, (hi - lo) / 2)

        def val(poly):
            centered = poly(P([mid, 1]))
            return D(centered(interval), [centered.derivative()(interval), 0, 0])

        r = val(den)
        if r.x > 0:
            terms = []
            for n, e, v in zip(nums, en, V):
                scale = r + (abs(val(n)).maximum(r * abs(v))) * rho
                u = val(e) / scale
                terms.append(u * u)
            f = terms[0] + terms[1] - 2
            if f.x > 0 or f.d[0] < 0:
                return
        require(hi - lo > A("1e-12"), ("exclusion", lo, hi))
        # Right to left: a negative derivative propagates positivity leftward.
        check(mid, hi)
        check(lo, mid)

    lower = A({381: 2, 883: 3, 335: 4, 448: 5}[no]) / 16
    require(
        s * lower < (A("0.5") if no == 381 else A("0.8") if no == 883 else A("1.2")),
        "floor",
    )
    check(lower, A(1))


def path(block, last, r):
    outputs = []
    for point in block[:-1]:
        y = step(variables(point, r))
        outputs.append(y)
    q, p, h = variables(block[-1], r)
    w = trial([q, p], h)[1] if last else None
    return outputs, w


def row_norm(M):
    return max(
        sum(abs(x) if i < 3 else abs(x) / W for i, x in enumerate(row)).upper()
        for row in M.tolist()
    )


def linear(block, last, L, periodic=False):
    """Enclose the inverse of the finite block matrix of dyadic midpoint slopes."""
    N = len(block) * 3
    b, w = path(block, last, 0)
    B = Mat(N, N)
    for i in range(3):
        for j in range(3):
            B[i, j if i < 2 else N - 3 + j] = (
                w.d[j].mid() if i == 2 and last else L[i][j]
            )

    for i, y in enumerate(b):
        for j, v in enumerate(y):
            B[3 * i + 3 + j, 3 * i + 3 + j] = 1
            for k in range(3):
                B[3 * i + 3 + j, 3 * i + k] = -v.d[k].mid()
    if periodic:
        for i in range(3):
            for j in range(3):
                B[i, j] = int(i == j)
                B[i, N - 3 + j] = -int(i == j)
    return B.inv()


def checkblock(block, last, L, inv):
    """Check inhomogeneous defect, on-block variation and transfer to neighbors."""
    for point in block:
        q, p, h = [x + A(0, A("1e-13")) for x in point]
        r2 = q * q + 2 * z * p * q + p * p
        require(1 < h < 10 and A("0.00001") < r2 < 100, "outside D")
    N = len(block) * 3
    b, w = path(block, last, 0)
    if last:
        require(abs(w.x - 1) < eps / 4, ("last", w.x))
    for i, y in enumerate(b):
        for j, v in enumerate(y):
            require(
                abs(block[i + 1][j] - v.x) < eps / (4 * W),
                ("defect", i, block[i + 1][j] - v.x),
            )
    norm = row_norm(inv)
    require(norm * eps < A("1e-13"), ("norm", norm))
    b1, w1 = path(block, last, norm * eps)
    change = max(
        sum(abs(y - x.mid()) for x, y in zip(p.d, q.d)).upper()
        for a, a1 in zip(b, b1)
        for p, q in zip(a, a1)
    )
    if last:
        change = change.max(sum(abs(y - x.mid()) for x, y in zip(w.d, w1.d)) / W)
    defect = change * norm * W
    require(defect < A(1) / 4, ("change", change, defect))
    C = Mat(3, N)
    for i in range(3):
        for j in range(3):
            C[i, N - 3 + j if i < 2 else j] = L[i][j]
    M = C * inv
    rows = M.tolist()
    if last:
        rows = rows[2:]
    gain = row_norm(Mat(rows))
    require(gain < A(1) / 4, ("gain", gain))
    return float(norm), float(defect), float(gain)


def residual(block, last, L, prev, nxt):
    b, w = path(block, last, 0)
    r = []
    for i, di in enumerate(L):
        if i < 2:
            a, h = block[0], prev[-1]
        elif not last:
            a, h = block[-1], nxt[0]
        else:
            r.append(w.x - 1)
            continue
        r.append(sum(t * (x - y) for t, x, y in zip(di, a, h)))
    for y, t in zip(b, block[1:]):
        r.extend(x - p.x for x, p in zip(t, y))
    return r


def correction(block, B, r):
    z = B * Mat([[x] for x in r])
    return [
        [(x - z[3 * i + j, 0]).mid() for j, x in enumerate(p)]
        for i, p in enumerate(block)
    ]


def refine(p, t, L):
    """The preliminary corrections need not converge, only final checks decide."""
    m = len(p)
    p = p + [p[0]]
    B = linear(p, False, L, True)
    for _ in range(3):
        r = residual(p, False, L, p, p)
        r[:3] = [x - y for x, y in zip(p[0], p[-1])]
        p = correction(p, B, r)
    p[-1] = p[0]
    n = (len(t) - 1) // m
    blocks = [p] + [t[j * m : (j + 1) * m + 1] for j in range(n)]
    inv = [linear(z, i == n, L) for i, z in enumerate(blocks)]
    for k in range(15):
        rhs = [
            residual(z, i == n, L, blocks[i - 1], blocks[(i + 1) % (n + 1)])
            for i, z in enumerate(blocks)
            if i
        ]
        rr = max(abs(v).upper() for r in rhs for v in r)
        if rr < eps / (8 * W):
            break
        blocks = [p] + [
            correction(z, B, r) for z, B, r in zip(blocks[1:], inv[1:], rhs)
        ]
    # The first block recurs infinitely often to the left. When followed by
    # itself, its endpoint mismatch is zero. Test the exceptional join too.
    stats = []
    for i, z in enumerate(blocks):
        r = residual(z, i == n, L, blocks[i - 1] if i else p, blocks[(i + 1) % (n + 1)])
        require(all(abs(a) < eps / 4 for a in r[:3]), ("join", i, r[:3]))
        stats.append(checkblock(z, i == n, L, linear(z, i == n, L)))
    print("Maximum norm, variation and transfer:", tuple(map(max, zip(*stats))))
    return blocks[-1][-1]


def solve(tag, row, name, decimal):
    ctx.prec = 128
    global z, rho, power, sigma, eta, Rc, Ec, W, eps, c, no
    z, rho = map(exact, row["params"])
    c = int(tag[1])
    power = A(-1) / (2 * c)
    no = row["id"]
    sigma = A(9) / 10 if decimal else exact(0.9)
    eta = A(1) / 5 if decimal else exact(0.2)
    Rc = [A(1), A(1), A(1) / 2, A(1) / 6]
    if c == 3:
        Ec = [0] * 3 + [A(1) / 48, A(1) / 48]
    else:
        Rc += [A(1) / 24, A(1) / 120, A(1) / 600]
        Ec = [0] * 5 + [A(t) / 120000 for t in (97, -39, 5)]
    W = 256
    eps = A(2) ** (-51)
    obj = json.loads(name.read_text(encoding="utf-8"))
    require(obj["case"] == no, "wrong case")
    p, t, L = (
        [[exact(a) for a in s] for s in obj[key]] for key in ["period", "tail", "frame"]
    )
    require(abs(Mat(L).det()) > 0, "frame")
    require(len(p) > 0 and len(t) == 12 * len(p) + 1, "length")
    end = refine(p, p * 5 + t, L)
    exclude(end)
    print("Missing predecessor at accepted switch near", [float(x) for x in end])


if __name__ == "__main__":
    for tag, ids in [("23", [381, 883]), ("45", [335, 448])]:
        data = ROOT / f"results/rk{tag}-controller/oscillator/render/analysis.json"
        rows = json.loads(data.read_text(encoding="utf-8"))["runs"]
        require([r["id"] for r in rows] == ids, "wrong cases")
        for row in rows:
            case = row["id"]
            for decimal in (False, True):
                print("Case", case, "decimal" if decimal else "binary64", flush=True)
                solve(tag, row, ROOT / f"records/steps-switch-{case}.json", decimal)
