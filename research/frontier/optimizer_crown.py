"""Case 847. Isolate the period-two source, close homoclinic paths and verify the volume sample."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import arb as A, arb_mat as Matrix, ctx
import numpy as np
from scipy.stats import qmc

from optimizer_sheets import column, inverse, max_norm_bound, require

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/closures"))
import optimizer_wings as wings  # noqa: E402

DATA = ROOT / "results/adamax-geometry"
INPUT_SHA = "8758241d5f9cf5f1a6d22d139200c71a1b7727fae98f79c6a0b616bd9ba7a249"


def disk(parameters):
    b = parameters[0]
    d = (1-b)/(2*(1+b))
    return (
        column(d-parameters[2], -2*d*(d-parameters[2])),
        Matrix([[1, 0], ["-.029", ".639"]]))


def source(parameters):
    b, c, e = parameters
    a = 1-b
    require(0 < b < c < 1 and e > 0)
    require(6 < c/(c-b) and c/(c-b)+e < 7)
    speed = A("1.000000005", "5e-9")
    require(1/(1-b**181) < A("1.00000001"))
    Z, B = disk(parameters)
    h = A(0, A(".0005"))
    point = Z+B*column(h, h)
    p, m = point
    require(p > A(".232") and p < A(".235") and m < A("-.108"))
    require(A(".22")*(A(".22")+p) < -m and (p+e)/c < A(".55"))
    require((p+e)**2+4*speed*m < 0)

    # Target is a reset. If its predecessor used a memory step, all older
    # steps through the sixth would have to be memory steps as well.
    for i in range(22, 55):
        u = A(i).union(A(i+1))/100
        x, y = p, m
        for j in range(1, 7):
            x += speed*y/u
            y = (y-a*x)/b
            if j >= 2:
                require(abs(x)+e < u)
            u /= c
        require(u > 7)

    _, J = inverse(point, "b", parameters)
    require(max_norm_bound(B.inv()*J*B, A(".99")))
    U = (e-p+((e-p)**2-4*speed*m).sqrt())/2
    require(U > e and p+e > c*U)
    v = B.inv()*column(1, -a/b)*(-m/(2*U+p-e))
    require(sum(s*s for s in v) < 1)
    require(A(".99")*A(".0005")+A("1e-8") < A(".0005"))


def from_cycle(parameters):
    # Every point of this segment before a reset has a bounded prehistory.
    Z, B = disk(parameters)
    C = B.inv()
    p = column(".19", "-.2222015")
    h = column(0, A(0, ".0000695"))
    P, L = B, C
    for _ in range(220):
        _, J = inverse(p+P*L*h, "b", parameters)
        target, J0 = inverse(p, "b", parameters)
        p = -target
        raw = np.array((-C*J0*P).tolist(), dtype=float)
        Q = B*Matrix(np.round(np.linalg.qr(raw)[0], 10).tolist())
        L = -Q.inv()*J*P*L
        P = Q
    reached = C*(p-Z)+C*P*L*h
    require(sum(v*v for v in reached) < A(".0005")**2)


def loops(parameters):
    b, c, e = parameters
    a = 1-b
    center, frame, r, h, lower, strips = wings.CASES[847]
    Z, B, R, H = column(*center, 0), Matrix(frame), A(r), A(h)
    C = B.inv()
    require(len(strips) == 12 and lower == ".3485")
    previous = -R
    for strip in strips:
        l, u = map(A, strip[-2:])
        require(previous < l < u < R)
        previous = u
        wings.verify(Z, B, C, R, H, parameters, strip)
    require(sum((-A(lower)*s[0]).exp() for s in strips) > 1)

    delta, top = A("5.86e-6"), A("8.48e-7")
    require((a-b*delta)/(top+e)-1 > 100000)
    require((top+e)/(1-(top+e)/(a-b*delta)) < delta)
    require(top*delta < A("5e-12"))

    def advance(z, n):
        q = column(*(t.mid() for t in z))
        residual = z-q
        J = Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 0]])
        for _ in range(n):
            D = wings.update(q+J*residual, parameters)
            q = wings.update(q, parameters, False)
            if D is None or q is None:
                return None
            J = D*J
        return q+J*residual

    def launch(s, n, face=0):
        x, m = (s, A("-5e-12").union(A(0))) if n == 6 else (A(".19"), s)
        z = advance(column(x, m, 0), n)
        if z is None:
            return False
        t, v, _ = C*(z-Z)
        x, _, u = z
        return abs(v) < H and x+e > c*u and (face == 0 or t*face > R)

    for n, L, U in [(6, "5.18e-7", "8.48e-7"), (7, "-.222271", "-.222132")]:
        l, u = A(L), A(U)
        require(launch(l, n, -1) and launch(u, n, 1))
        queue = [(l, u)]
        count = 0
        while queue:
            p, q = queue.pop()
            count += 1
            if launch(p.union(q), n):
                continue
            require(q-p > A("1e-14"))
            queue.extend([(p, (p+q)/2), ((p+q)/2, q)])
        print("Entry through", n, "updates,", count, "boxes", flush=True)

    rho, max_p = A(".2"), A(".225")
    w = max_p+e
    v = c*w
    require(rho*max_p+e < v and rho > 0 and rho < 1)
    require(b*w/rho+v*rho < a-b*w-v)
    require((c-rho)*A(".16") > (1-c)*e)

    def terminal(t, y, side):
        z = advance(Z+B*column(t, y, 0), 4)
        if z is None:
            return False
        x, m, u = z
        p = -x
        if not (p > A(".16") and p < max_p and p+e > c*u):
            return False
        if side == 0:
            return True
        W, V = p+e, c*(p+e)
        h1 = (b*W*p+V*p*A(".02", ".02"))/(a-b*W-V)
        error = -m-(W*(p+h1)-a*p)/b
        return side*error > 0

    l, u = A(".055"), A(".068")
    require(-R < l < u < R)
    queue = [(l, u, -H, H, 0), (l, l, -H, H, 1), (u, u, -H, H, -1)]
    count = 0
    while queue:
        x, y, i, j, side = queue.pop()
        count += 1
        if terminal(x.union(y), i.union(j), side):
            continue
        require(y-x+j-i > A("1e-12"))
        if y-x > j-i:
            queue.extend([(x, (x+y)/2, i, j, side), ((x+y)/2, y, i, j, side)])
        else:
            queue.extend([(x, y, i, (i+j)/2, side), (x, y, (i+j)/2, j, side)])
    print("Four-step exit into the stable graph test,", count, "boxes", flush=True)


def membership(point, parameters):
    b, c, e = parameters
    a = 1-b
    Z, _ = disk(parameters)
    X, M, U = map(A, point)
    for i in range(129):
        if abs(X)+e > c*U and X*M < 0 and abs(abs(X)-Z[0, 0]) > A(".0005"):
            p, m = abs(X), -abs(M)
            for _ in range(220):
                P = e-p
                W = (P+(P*P-4*m).sqrt())/2
                if not W > e or not p+e > c*W:
                    break
                p = W-e
                m = (-m-a*p)/b
                if not m < 0:
                    break
            else:
                x = p-Z[0, 0]
                w = (m-Z[1, 0]+A(".029")*x)/A(".639")
                if x*x+w*w < A(".0005")**2:
                    return i+1
        M = b*M+a*X
        U = (abs(X)+e).max(c*U)
        require(U > 0)
        X -= M/U
    raise ValueError("unresolved membership")


def biased(x, parameters):
    b, c, e = parameters
    a = 1-b
    m, u, power = A(0), A(0), A(1)
    for t in range(1, 191):
        power *= b
        m = b*m+a*x
        u = (abs(x)+e).max(c*u)
        require(u > 0)
        x -= m/((1-power)*u)
        if t == 180:
            require(abs(x) < 6 and u < 6)
    require(abs(abs(x)-disk(parameters)[0][0, 0]) > A(".0005"))


def arithmetic(archive, coordinates, amplitudes):
    b, c, e = map(Fraction, archive["parameters"])
    a = 1-b

    def valuation(q):
        n, d = q.numerator, q.denominator
        require(n != 0)
        return (n & -n).bit_length()-(d & -d).bit_length()

    def unit(q):
        z = q*Fraction(2)**(-valuation(q))
        return z.numerator*pow(z.denominator, -1, 8) % 8

    require([valuation(q) for q in (b, a, c, e)] == [-32, -32, -54, -70])
    require(unit(b) == 7 and unit(c) == 5)

    def verify(point, portrait=False):
        x, m, u = map(Fraction, point)
        for t in range(7):
            if t:
                X, M, U = map(valuation, (x, m, u))
                if X < -70 and M < X and X+U <= M and (2*X-M) % 32:
                    if portrait:
                        require(t == 4 and (X, M, U) == (-114, -184, -70) and unit(m) == 5)
                    return t
            require(abs(x)+e != c*u)
            m = b*m+a*x
            u = max(abs(x)+e, c*u)
            x -= m/u
        raise ValueError("unresolved valuation seed")

    verify(archive["start"], True)
    for x in amplitudes:
        verify([x, 0, 0])
    times = [verify(point) for point in coordinates.tolist()]
    print("Nonrepetition for portrait, cold and volume starts. Latest seed", max(times), flush=True)


def cohort(parameters, archive):
    protocol = json.loads((DATA / "cohorts/protocol.json").read_text())
    amplitudes = protocol["cold_amplitudes"]
    require(len(amplitudes) == 22)
    for x in amplitudes:
        biased(A(x), parameters)
    times = [membership([x, 0, 0], parameters) for x in amplitudes]
    require(max(times) <= 118)
    print("22 signed starts by step", max(times), "and 22 biased starts verified", flush=True)
    lib = json.loads((DATA / "upstream-long/protocol.json").read_text())
    alpha = A(lib["alpha"])
    x, e = A(lib["initial_theta"])/alpha, A(lib["epsilon"])/alpha
    require(abs(e-parameters[2]) < A("1e-15"))
    biased(x, [*parameters[:2], e])

    protocol = json.loads((DATA / "approach/protocol.json").read_text())
    lo, hi = np.array(protocol["box_bounds"][0])
    points = qmc.Sobol(3, scramble=True, seed=protocol["seed"]).random_base2(15)
    coordinates = lo+points*(hi-lo)
    require(sha256(coordinates.astype("<f8").tobytes()).hexdigest() == INPUT_SHA)
    arithmetic(archive, coordinates, amplitudes)
    times = [membership(point.tolist(), parameters) for point in coordinates]
    require(len(times) == 32768 and max(times) <= 129)
    print("All", len(times), "volume starts by step", max(times))


def main():
    ctx.prec = 1500
    archive = json.loads((DATA / "render/analysis.json").read_text())["runs"][0]
    require(archive["id"] == 847)
    parameters = list(map(A, archive["parameters"]))
    family = [t+A(0, "1e-15") for t in parameters]
    source(family)
    with ctx.workprec(160):
        loops(family)
    from_cycle(parameters)
    x, m, u = [t+A(0, "1e-5") for t in map(A, archive["start"])]
    b, c, e = parameters
    m = b*m+(1-b)*x
    require(abs(x)+e < c*u and x-m/(c*u) < A("-.5"))
    cohort(parameters, archive)


if __name__ == "__main__":
    main()
