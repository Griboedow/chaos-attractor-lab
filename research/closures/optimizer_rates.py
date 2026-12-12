"""Finite Lyapunov bounds and a Case 39 basin test. Run as a script."""
import json
from pathlib import Path

from flint import arb as A, arb_mat as Matrix, ctx
import numpy as np
from scipy.stats import qmc

from optimizer_switch import get

DATA = Path(__file__).resolve().parents[2] / "results/yogi-tanh"
WARMUP = 10000
DURATION = 4096
# Each row gives the precision schedule and rounded-out rate endpoints in 1e-4.
BOUNDS = {
    39: (7, (808, 810), (91, 95), (-630, -628)),
    "39 with bias": (7, (783, 785), (117, 121), (-626, -624)),
    44: (23, (2015, 2017), (-2010, -2007), (-35493, -35490)),
    7590: (25, (3080, 3083), (-730, -726), (-4595, -4592)),
    4214: (11, (508, 511), (112, 116), (-955, -953)),
    125: (12, (1122, 1124), (209, 213), (-1679, -1676)),
    670: (7, (210, 213), (-170, -167), (-240, -237)),
}


def require(condition):
    if not condition:
        raise ValueError("unresolved growth or contraction bound")


def packet(folder):
    archive = json.loads((DATA / folder / "analysis.json").read_text())["runs"]
    return next(row for row in archive if row["id"] == 39)


def inputs(case):
    if case == 39:
        row = packet("render")
        return row["parameters"], row["start"]
    if case == "39 with bias":
        row = packet("upstream")
        return row["parameters"], row["initial"]
    return get(case, "parameters"), get(case, "exact")


def second_compound(J):
    # Oriented pairs (0,1), (1,2), (2,0), in that order.
    return Matrix([[J[i, l]*J[(i+1) % 3, (l+1) % 3] - J[i, (l+1) % 3]*J[(i+1) % 3, l]
                    for l in range(3)] for i in range(3)])


def rates(case):
    parameters, start = inputs(case)
    smooth = len(parameters) == 4
    factor, *bounds = BOUNDS[case]
    n = WARMUP+DURATION
    ctx.prec = n*factor//10+1200
    x, m, v = map(A, start)
    b, c, e = map(A, parameters[:3])
    a, g = 1-b, 1-c
    identity = Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    tangent = area = identity
    determinant = bpower = cpower = A(1)
    for j in range(1, n+1):
        if j % 1024 == 0:
            ctx.prec = max(2400, (n-j)*factor//10+1200)
        P = x*x
        if smooth:
            k = A(parameters[3])
            T = (k*(v-P)).tanh()
        else:
            require(v > P or v < P)
            T = 1 if v > P else -1
        m = b*m+a*x
        v -= g*T*P
        require(v > 0)
        s = v.sqrt()
        d = e+s
        r = 1
        if case == "39 with bias":
            bpower *= b
            cpower *= c
            r = (1-cpower).sqrt()/(1-bpower)
        if j > WARMUP:
            q = k*g*(1-T**2)*P if smooth else 0
            determinant *= b*(1-q)
            dx, dv = 2*x*(q-g*T), 1-q
            h = m*r/(2*s*d*d)
            J = Matrix([[1-a*r/d+h*dx, -b*r/d, h*dv], [a, b, 0], [dx, 0, dv]])
            tangent = J*tangent
            area = second_compound(J)*area
        x -= m*r/d
    f = sum(y**2 for y in tangent).sqrt()
    w = sum(y**2 for y in area).sqrt()
    D, C = abs(determinant), A(3).sqrt()
    intervals = [(f/C, f), (w/(C*f), C*w/f), (D/w, C*D/w)]
    for (lo, hi), (l, h) in zip(intervals, bounds, strict=True):
        require(lo.log()*10000 > l*DURATION and hi.log()*10000 < h*DURATION)
    print(case, "verified", bounds, "in units of 1e-4", flush=True)


def fixed_ray():
    protocol = json.loads((DATA / "cohorts/protocol.json").read_text())
    row = protocol["boxes"][0]
    require(row["id"] == 39)
    low, high = map(np.array, (row["lower"], row["upper"]))
    volume = qmc.Sobol(3, scramble=True, seed=2026110164).random_base2(6)
    point = (low+volume[4]*(high-low)).tolist()
    require(point == [-.07626075222423878, -.0012163315173178493, .2787112573171904])
    ctx.prec = 1200
    x, m, v = map(A, point)
    b, c, e, k = map(A, inputs(39)[0])
    a = 1-b
    for _ in range(3000):
        m = b*m+a*x
        v -= (1-c)*(k*(v-x*x)).tanh()*x*x
        require(v > 0)
        x -= m/(v.sqrt()+e)
    lo, hi = A(".11569222"), A(".11569223")
    rho, q = A("1e-8"), A(".99")
    require(abs(x) < rho and 16*abs(m) < rho and lo+72*rho**2/(1-q*q) < v < hi)
    d = lo.union(hi).sqrt()+e
    Q = Matrix([[1-a/d, -b/(16*d)], [16*a, b]])
    P = Matrix([[1, 0], [0, 1]])
    for n in range(1, 19):
        P = Q*P
        bound = 2 if n < 18 else q
        for i in range(2):
            require(abs(P[i, 0])+abs(P[i, 1]) < bound)
    print("Fixed-ray convergence at index 4 in the Case 39 box.")


if __name__ == "__main__":
    fixed_ray()
    for key in BOUNDS:
        rates(key)
