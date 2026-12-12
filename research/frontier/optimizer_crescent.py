"""Case 39. Two contracting inverses, three expanding directions, 18 disjoint phases.

Run with Python 3.12, python-flint 0.9 and SciPy. Brent's method only
proposes centers for a scalar root enclosure. The tests use Arb intervals.
"""
from itertools import product
import json
from math import acosh, sqrt, tanh
from pathlib import Path

from flint import arb as A, arb_mat as Matrix, ctx
from scipy.optimize import brentq

DATA = Path(__file__).resolve().parents[2] / "results/yogi-tanh"
ctx.prec = 128


def require(condition):
    if not condition:
        raise ValueError("unresolved Case 39 certificate")


def column(*entries):
    return Matrix([[x] for x in entries])


def row(L, i):
    return Matrix([[L[i, j] for j in range(3)]])


def join(*rows):
    return Matrix([list(r) for r in rows])


def outer(u, v):
    return u.transpose()*v


def apply(d, h):
    return (d*h)[0, 0]


def activation(x):
    return x.lower().tanh().union(x.upper().tanh())


def case(folder):
    archive = json.loads((DATA / folder / "analysis.json").read_text())["runs"]
    return next(row for row in archive if row["id"] == 39)


radii = ("2e-8", "2e-8", "2e-8", ".001")
parameters = [A(str(t), A(d)) for t, d in zip(case("render")["parameters"], radii, strict=True)]
b, c, e, k = parameters
a, g = 1-b, 1-c
Z = column(".1363793", ".00116436", ".02830534")
B = Matrix([[".4702", "-.4030", ".34266"],
            [".06796", "-.00625", "-.03584"],
            ["-.16796", "-.32812", ".13963"]])/1000
W = Matrix([[".74532", 0, ".15045"],
            [".072795", ".110415", "-.051128"],
            [".045409", "-.65188", "-.987295"]])/1000
C, D = B.inv(), W.inv()
R = Matrix([[-1, 0, 0], [0, -1, 0], [0, 0, 1]])
I = Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
LIMIT = A(".79")


def center_root(P, V, side):
    # Solve t - g*k*P*tanh(t) = k*(V-P) at the cell center.
    weight = g*k*P
    offset = k*(V-P)
    w, y = float(weight), float(offset)
    cut = acosh(sqrt(w)) if w > 1 else 0
    left, right = {-1: (y-w-1, -cut), 1: (cut, y+w+1), 0: (-cut, cut)}[side]
    if not left < right:
        return None
    try:
        t = A(brentq(lambda z: z-w*tanh(z)-y, left, right))
    except ValueError:
        return None
    radius = A("1e-8")
    for _ in range(10):
        L, H = t-radius, t+radius
        lo, hi = L-weight*L.tanh()-offset, H-weight*H.tanh()-offset
        if (side and lo < 0 < hi) or (not side and hi < 0 < lo):
            slope = 1-weight*(1-activation(t+A(0, radius))**2)
            if not abs(slope) > 0:
                return None
            return t-(t-weight*t.tanh()-offset)/slope
        radius *= 10
    return None


def pullback(center, L, H, h, side):
    # L is the Jacobian at the cell center, H bounds three Hessians
    # throughout the cell. All derivatives refer to the original B chart.
    X, M, V = center
    DX0, DM0, DV0 = (row(L, i) for i in range(3))
    HX, HM, HV = H
    DM, DV = DM0+h.transpose()*HM, DV0+h.transpose()*HV
    Vbox, Mbox = V+apply(DV, h), M+apply(DM, h)
    if not Vbox > 0:
        return None
    s, s0 = Vbox.sqrt(), V.sqrt()
    d, d0 = s+e, s0+e
    x = X+M/d0
    du = -1/(2*s*d*d)
    ddu = (3*s+e)/(4*s**3*d**3)
    dx0 = DX0+DM0/d0-DV0*(M/(2*s0*d0*d0))
    hx = (HX+HM/d+HV*(Mbox*du)+(outer(DM, DV)+outer(DV, DM))*du
          + outer(DV, DV)*(Mbox*ddu))
    dx = dx0+h.transpose()*hx
    m = (M-a*x)/b
    dm0, hm = (DM0-a*dx0)/b, (HM-a*hx)/b
    p, xb = x*x, x+apply(dx, h)
    P = xb**2
    dp0, hp = dx0*(2*x), hx*(2*xb)+outer(dx, dx)*2
    dp = dp0+h.transpose()*hp

    t0 = center_root(p, V, side)
    if t0 is None:
        return None
    T0 = t0.tanh()
    J0 = 1/(1-g*k*p*(1-T0**2))
    dt0 = (DV0+dp0*(g*T0-1))*(k*J0)
    v = p+t0/k if not side else V+g*p*T0
    dv0 = dp0+dt0/k
    # Continue the chosen inverse over every segment from the center.
    # A strict derivative bound rules out a first exit from the trial band.
    band = t0
    for attempt in range(8):
        T = activation(band)
        slope = 1-g*k*P*(1-T**2)
        if not ((side and slope > 0 and band*side > 0) or (not side and slope < 0)):
            return None
        J = 1/slope
        dt = (DV+dp*(g*T-1))*(k*J)
        margin = abs(apply(dt, h)).upper()
        if attempt and margin < radius:
            break
        radius = margin*A("1.15")+A("1e-12")
        band = t0+A(0, radius)
    else:
        return None
    hv = (HV*J+hp*((g*T-1)*J+1)
          + (outer(dp, dt)+outer(dt, dp)-outer(dt, dt)*(2*P*T))*(g*(1-T**2)*J))
    dv = dv0+h.transpose()*hv
    if not v+apply(dv, h) > 0:
        return None
    return column(x, m, v), join(dx0, dm0, dv0), [hx, hm, hv]


def contraction(J):
    Q = I*LIMIT**2-J.transpose()*J
    return Q[0, 0] > 0 and Q[0, 0]*Q[1, 1]-Q[0, 1]**2 > 0 and Q.det() > 0


def verify_cell(t, h, choice):
    z, L, H = Z+B*t, B, [I*0]*3
    phases = []
    for side in [choice, 0, -1, -1, 1, 1, 1, 1, 1]:
        phases.append(z+L*h+column(*(apply(h.transpose()*j, h)/2 for j in H)))
        result = pullback(z, L, H, h, side)
        if result is None:
            return None
        z, L, H = result
    error = join(*(h.transpose()*v for v in H))
    image = C*(R*z-Z)+(C*R*L)*h+C*R*error*h/2
    if not (all(abs(y) < 1 for y in image) and image[2, 0]*(1+2*choice) > A(".05")):
        return None
    if not contraction((D*R*L)*(C*W)+(D*R)*error*(C*W)):
        return None
    return phases


def main():
    for field in ("parameters", "scout_parameters"):
        for p, t in zip(parameters, case("upstream")[field], strict=True):
            require(p.contains(A(t)) and p.contains(A(str(t))))
    enclosure = None
    for choice in (-1, 0):
        count = 0
        stack = [(column(0, 0, 0), A(1), 0)]
        while stack:
            t, u, depth = stack.pop()
            count += 1
            phases = verify_cell(t, column(*([A(0, u)]*3)), choice)
            if phases is not None:
                if enclosure is None:
                    enclosure = phases
                else:
                    for current, other in zip(enclosure, phases, strict=True):
                        for i in range(3):
                            current[i, 0] = current[i, 0].union(other[i, 0])
                continue
            require(depth < 6 and count < 50000)
            for direction in product((-1, 1), repeat=3):
                stack.append((t+column(*direction)*(u/2), u/2, depth+1))
        print("First branch", choice, "checked cells", count, flush=True)
    # Depth one is a strict positive peak in the companion attraction proof.
    x, m, v = enclosure[1]
    require(A(".073") < x < 1 and m < 0 < b*m+a*x and 0 < v < A("1.56")*x**2)
    phases = enclosure+[R*z for z in enclosure]
    for i, current in enumerate(phases):
        for other in phases[:i]:
            require(any(not x.overlaps(y) for x, y in zip(current, other, strict=True)))
    require(A(2).log()/9 > A(".077") and -LIMIT.log()/9 > A(".026"))
    print("18 disjoint phases. Entropy > .077. All three expansion rates > .026.")


if __name__ == "__main__":
    main()
