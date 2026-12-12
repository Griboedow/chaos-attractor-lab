"""Rigorous two-block coding of the three archived intensity-memory Ikeda maps.

Only the preconditioner proposal uses floating point. All accepted bounds
use fixed-point integer intervals. Read docs/attraction-extensions.md first.
"""
from dataclasses import dataclass
import json
from pathlib import Path


D = 10**22
RADIUS = D // 10**4
CASES = (
    ("Memory Scroll", (87, 45, 120, 1600), 30, 14),
    ("Loop and fan", (77, 67, 280, 2700), 30, 15),
    ("Braided ring", (96, 68, 270, 2700), 38, 14),
)


def require(ok, label):
    if not ok:
        raise ValueError(f"Unverified: {label}")


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    def __add__(self, other):
        return I(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        q = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return I(min(q)//D, -(-max(q)//D))

    def divide(self, n):
        require(n > 0, "positive divisor")
        return I(self.lo//n, -(-self.hi//n))

    def reciprocal(self):
        require(self.lo > 0, "reciprocal")
        return I(D*D//self.hi, -(-D*D//self.lo))

    def mag(self):
        return max(abs(self.lo), abs(self.hi))


ZERO = I(0, 0)
ONE = I(D, D)
TWO = I(2*D, 2*D)


def trig(phi):
    """Degree 20 Taylor polynomial at phi/32 with remainder <= 1/21!."""
    t = phi.divide(32)
    require(t.mag() <= D, "trigonometric reduction")
    power = ONE
    error = D // 10**19  # 21! > 10^19
    sn = cs = I(-error, error)
    for k in range(21):
        if k:
            power = (power*t).divide(k)
        term = power if k % 4 < 2 else -power
        if k % 2:
            sn = sn + term
        else:
            cs = cs + term
    for _ in range(5):
        sn, cs = TWO*sn*cs, cs*cs - sn*sn
    return sn, cs


def matvec(a, v):
    return [sum((x*y for x, y in zip(row, v, strict=True)), ZERO) for row in a]


def mm(a, b):
    return list(zip(*(matvec(a, col) for col in zip(*b))))


def evaluate(case, p):
    b, r, theta, c = case
    x, y, u = p
    v = r*u + (ONE-r)*(x*x + y*y)
    inv = (ONE + v).reciprocal()
    sn, cs = trig(theta - c*inv)
    a, d = b*cs, b*sn
    X, Y = a*x - d*y, a*y + d*x
    slope = c*inv*inv
    dv = [TWO*(ONE-r)*x, TWO*(ONE-r)*y, r]
    jac = [[a, -d, ZERO], [d, a, ZERO], [ZERO]*3]
    for i, t in enumerate((-Y*slope, X*slope, ONE)):
        for j in range(3):
            jac[i][j] = jac[i][j] + t*dv[j]
    return [ONE+X, Y, v], jac


def decode(row):
    require(len(row) == 3 and all(type(t) is int for t in row), "integer triple")
    return [I(t*10**9, t*10**9) for t in row]  # 13 decimal places


def det(a):
    x, y, z = a
    return sum((x[i]*(y[(i+1)%3]*z[(i+2)%3] - y[(i+2)%3]*z[(i+1)%3])
                for i in range(3)), ZERO)


def propose_inverse(own):
    """Gauss-Jordan on midpoints. The result is only an untrusted guess."""
    n = len(own)
    a = [[0.] * n + [float(i == j) for j in range(n)] for i in range(n)]
    for i, row in enumerate(own):
        for j, x in row.items():
            a[i][j] = (x.lo + x.hi) / (2*D)
    for j in range(n):
        k = max(range(j, n), key=lambda k: abs(a[k][j]))
        a[j], a[k] = a[k], a[j]
        pivot = [t/a[j][j] for t in a[j]]
        for k, row in enumerate(a):
            if k != j and row[j]:
                a[k] = [t-row[j]*u for t, u in zip(row, pivot)]
        a[j] = pivot
    return [[round(t*D) for t in row[n:]] for row in a]


def check_bounds(C, jac, residual):
    """Return rigorous sup bounds for I - CJ and C H(0), scaled by D^2."""
    n = len(C)
    # J has n own columns, 3 from previous, 3 from next. Use exact integer
    # midpoint products with a separate sum of interval radii per equation.
    terms = []
    for row in jac:
        mids, rad = [], 0
        for j, val in row.items():
            mid = (val.lo + val.hi)//2
            mids.append((j, mid))
            rad += val.hi - mid
        terms.append((mids, rad))
    q = eta = 0
    for i, row in enumerate(C):
        acc = [0]*(n+6)
        acc[i] = D*D
        pad = err = 0
        for k, v in enumerate(row):
            mids, rad = terms[k]
            pad += abs(v)*rad
            err += abs(v)*residual[k].mag()
            for j, mid in mids:
                acc[j] -= v*mid
        q = max(q, pad + sum(map(abs, acc)))
        eta = max(eta, err)
    return q, eta


def verify(name, parameters, threshold, marker, data):
    case = [I(t*D//100-D//10**7, t*D//100+D//10**7) for t in parameters]
    W, V = ([decode(row) for row in data[key]] for key in ("W", "V"))
    for frame in W, V:
        require(len(frame) == 3, "frame size")
        d = det(frame)
        require(d.lo > 0 or d.hi < 0, "frame")
    pts = [[decode(data["point"])], [decode(row) for row in data["flight"]]]
    require(len(pts[1]) == 25 and 0 <= marker < 25, "flight length and marker")
    eps = I(-RADIUS, RADIUS)
    inflate = matvec(W, [eps]*3)
    boxes = []
    for k, template in enumerate(pts):
        boxes.append([])
        for j, p in enumerate(template):
            x, y, u = (v+w for v, w in zip(p, inflate))
            require(x.mag() < D and y.mag() < D and 0 < u.lo < u.hi < D,
                    "physical state")
            threshold_scaled = threshold*D//100
            require(y.lo > threshold_scaled if k and j == marker else
                    y.hi < threshold_scaled, "marker")
            boxes[k].append([x, y, u])
    VW = mm(V, W)
    jacobians = [[mm(mm(V, evaluate(case, p)[1]), W) for p in group] for group in boxes]
    values = [[evaluate(case, p)[0] for p in group] for group in pts]
    worst_q = worst_eta = 0
    for k, group in enumerate(pts):
        n = len(group)*3
        C = None
        for prev in (0, 1):
            for nxt in (0, 1):
                J = [{} for _ in range(n)]
                H = []
                for i in range(n):
                    t, row = divmod(i, 3)
                    # Row 0 compares the last step with the next block.
                    # Rows 1,2 compare with the previous block's last step.
                    if t:
                        a, b, src, dst = k, k, 3*(t-1), 3*t
                    elif row == 0:
                        a, b, src, dst = k, nxt, n-3, n+3
                    else:
                        a, b, src, dst = prev, k, n, 0
                    h = [p-q for p, q in zip(pts[b][t], values[a][t-1])]
                    H.append(matvec([V[row]], h)[0])
                    for j in range(3):
                        J[i][src+j] = -jacobians[a][t-1][row][j]
                        J[i][dst+j] = VW[row][j]
                if C is None:
                    C = propose_inverse([{j: v for j, v in row.items() if j < n} for row in J])
                q, eta = check_bounds(C, J, H)
                worst_q = max(q, worst_q)
                worst_eta = max(eta, worst_eta)
    print(f"{name}: q <= {-(-1000*worst_q//D**2)}/1000, "
          f"eta/radius <= {-(-1000*worst_eta//(D*RADIUS))}/1000")
    require(worst_q*5 < 3*D**2 and worst_eta*4 < D*RADIUS, "contraction and inclusion")


def main():
    data = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf-8"))
    require(11**24 < 10**25, "entropy lower bound")
    for case, templates in zip(CASES, data, strict=True):
        verify(*case, templates)


if __name__ == "__main__":
    main()
