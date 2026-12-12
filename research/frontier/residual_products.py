"""One-sided access to two-loop saddle graphs from three archived product starts.

Run with Python 3.11+ and python-flint 0.9.0. All shooting and width heuristics
only construct proposals. The final tests use the original maps in Arb.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "closures"))
from product import A, E, I, Mat, Model, col, ctx, diag, dot, exact, norm, point, require

# Cycle seed, period, entrance (end, phase), excursion endpoints and phases,
# padding before/after, marker, distance exponent, entropy lower bound.
SPECS = {
    6: ([-1.3672492725847198, 0.15733606268451938, -0.2839795467193766],
        4, (423, 0), (1001, 0, 1016, 0), (104, 276), 116, 193, "0.00858"),
    7: ([-1.2780786647714082, 0.06245108232699466, -0.5883803767889637],
        10, (1220, 9), (1646, 0, 1712, 0), (200, 280), 248, 631, "0.00539"),
    988: ([-0.12658865517722653, -0.11245292740174696, -0.15093538939093384],
          7, (607, 0), (681, 3, 693, 3), (91, 168), 99, 248, "0.00995"),
}


def orth(M):
    """Orthonormalize the first two columns, complete with the cross product."""
    x, y, _ = M.transpose().tolist()
    a = col(x) * (1/dot(x, x).sqrt())
    b = col(y) - a*dot(a.entries(), y)
    b = b * (1/dot(b.entries(), b.entries()).sqrt())
    i, j, k = a.entries()
    l, m, n = b.entries()
    return Mat([a.entries(), b.entries(), [j*n-k*m, k*l-i*n, i*m-j*l]]).transpose().mid()


def periodic(model, seed, period):
    x = point(seed)
    for _ in range(10):
        y, J = x, E
        for _ in range(period):
            y, H = model.evaluate(y, 1)
            J = H*J
        x = (x - (J-E).solve(y-x)).mid()
    cycle = []
    for _ in range(period):
        cycle.append(x)
        x = model.evaluate(x, 1)[0].mid()
    Q = E
    for _ in range(100):
        Q = orth(J*Q)
    return cycle, Q


def shoot(model, path, direction, Q):
    """One linearized shooting correction with a free initial scalar."""
    v, d = direction, col([0, 0, 0])
    stack = []
    for x, y in zip(path, path[1:]):
        z, J = model.evaluate(x, 1)
        g = J*v
        s = dot(g.entries(), g.entries()).sqrt()
        w = J*d + (z-y)
        h = g*(1/s)
        r = dot(h.entries(), w.entries())
        stack.append((v, d, s.mid(), r.mid()))
        v, d = h.mid(), (w-h*r).mid()
    t = (-(Q.transpose()*d)[0, 0]/(Q.transpose()*v)[0, 0]).mid()
    path[-1] = (path[-1] + v*t + d).mid()
    error = A(0)
    for i in reversed(range(len(stack))):
        v, d, s, r = stack[i]
        t = ((t-r)/s).mid()
        e = v*t+d
        path[i] = (path[i]+e).mid()
        error = max(error, norm(e))
    return error


def proposals(number):
    seed, p, (t, k), (a, h, b, g), (pre, post), *_ = SPECS[number]
    ctx.prec = 1200
    model = Model(number)
    archive = [col(list(map(exact, [.317, -.211, .419])))]
    for _ in range(max(t, b)):
        archive.append(model.evaluate(archive[-1], 1)[0].mid())
    ctx.prec = 1150
    model = Model(number)
    cycle, Q = periodic(model, seed, p)
    entry = archive[:t] + [cycle[i % p] for i in range(k, post+1)]
    excursion = ([cycle[i % p] for i in range(pre+h)] + archive[a:b]
                 + [cycle[i % p] for i in range(g, post+1)])
    for path in entry, excursion:
        v = col([1, 0, 0]) if path is entry else col(Q.transpose().tolist()[0])
        for precision, count in [(180, 10), (390, 2), (750, 2), (1150, 2)]:
            with ctx.workprec(precision):
                for _ in range(count):
                    if shoot(model, path, v, Q) < A(2)**(-precision+35):
                        break
        path[-1] = cycle[0]
    excursion[0] = cycle[0]
    return model, archive[0], Q, cycle+[cycle[0]], entry, excursion


def frames(model, path, Q, entry):
    """Trial widths by forward/backward relaxation. These floats prove nothing."""
    basis = [E if entry else Q]
    rows = []
    for i, x in enumerate(path[:-1]):
        y, J = model.evaluate(x, 1)
        linear = J*basis[-1]
        basis.append(orth(linear) if i+2 < len(path) else Q)
        inverse = basis[-1].inv()
        H = inverse*linear
        d = inverse*(y-path[i+1])
        rows.append([[float(v.abs_upper()) for v in row]+[float(d[k, 0].abs_upper())]
                     for k, row in enumerate(H.tolist())])
    base = [2.**-46, 2.**-56, 2.**-66]
    floor = 2.**-1040 if entry else 2.**-87
    widths = [[floor]*3 for _ in path]
    widths[-1] = base
    if not entry:
        widths[0] = base
    for _ in range(10):
        for i, R in enumerate(rows[:-1]):
            w = widths[i]
            for k in (1, 2):
                size = sum(w[l]*R[k][l] for l in I) + R[k][3]
                widths[i+1][k] = 1.002*(size + floor + sum(w)**2*1e6)
        for i in reversed(range(int(not entry), len(rows))):
            R, w = rows[i][0], widths[i]
            size = widths[i+1][0] + sum(w[l]*R[l] for l in (1, 2)) + R[3]
            w[0] = 1.002*(size + floor + sum(w)**2*1e6)/R[0]
    return [v*diag([exact(w) for w in row]) for v, row in zip(basis, widths, strict=True)]


def crossings(model, path, G):
    cube = col([A(0, 1)]*3)
    boxes = [x+g*cube for x, g in zip(path, G, strict=True)]
    limit = A("0.999")
    for i in range(len(G)-1):
        y = model.evaluate(path[i], 1)[0]
        J = model.evaluate(boxes[i], 1)[1]
        require(abs(J.det()) > 0, "Derivative")
        V = model.evaluate(boxes[i], 0)[0].entries()
        require(dot(V, V) > A(2)**-20, "Normalization bound")
        inverse = G[i+1].inv()
        M = inverse*J*G[i]
        t = inverse*(y-path[i+1])
        d = M[0, 0].mid()
        M[0, 0] -= d
        R = [t[k, 0].abs_upper()+sum(v.abs_upper() for v in row)
             for k, row in enumerate(M.tolist())]
        require(R[0]+1 < limit*abs(d) and R[1] < limit and R[2] < limit,
                f"Unproved crossing at {i}")
    return boxes


def separate(x, y, gap):
    require(any(abs(x[k, 0]-y[k, 0]) > A(gap) for k in I), "Marker separation")


def finite_growth(number, x0, t):
    gain, loss = {6: (185, 419), 7: (621, 210), 988: (241, 392)}[number]
    with ctx.workprec(3950):
        model = Model(number)
        x = x0 + col([A(0, A(2)**-3900)]*3)
        v, determinant = col([1, 0, 0]), A(1)
        for _ in range(t):
            J = model.evaluate(x, 1)[1]
            midpoint = x.mid()
            x = model.evaluate(midpoint, 1)[0] + J*(x-midpoint)
            v = J*v
            determinant *= abs(J.det())
        require(abs(v[0, 0]) > A(2)**gain and determinant < A(2)**-loss, "Archive growth")


def verify(number):
    model, x0, Q, short, entry, long = proposals(number)
    _, p, (t, _), _, _, marker, bits, rate = SPECS[number]
    require(0 < model.b < 1 and 0 < model.inv < 50 and
            all(abs(a) < 2 for row in model.levels for a in row), "Global bounds")
    finite_growth(number, x0, t)
    reference = Q*diag([A(2)**-k for k in (46, 56, 66)])
    for path in short, entry, long:
        G = frames(model, path, Q, path is entry)
        require(path[-1] == short[0] and G[-1] == reference, "Endpoint")
        if path is not entry:
            require(path[0] == short[0] and G[0] == reference, "Initial chart")
        boxes = crossings(model, path, G)
        if path is entry:
            offset = boxes[0]-x0
            require(abs(offset[0, 0]) > A(2)**(-bits-1) and norm(offset) < A(2)**-bits,
                    "Distance")
            require(G[0] == diag([G[0][i, i] for i in I]) and G[0][0, 0] > 0
                    and all(entry[0][i, 0] == x0[i, 0] for i in (1, 2)), "Axial start")
        elif path is short:
            phases = boxes[:-1]
            for i, x in enumerate(phases):
                for y in phases[:i]:
                    separate(x, y, "0.1")
        else:
            for y in phases+boxes[1:marker]+boxes[marker+1:-1]:
                separate(boxes[marker], y, "0.25")
    length, h = len(long)-1, A(rate)
    require(0 < h and (-p*h).exp()+(-length*h).exp() > 1, "Entropy")
    print(f"Case {number}, distance between 2^-{bits+1} and 2^-{bits}, "
          f"entry {len(entry)-1}, loops {p}/{length}, entropy above {rate}", flush=True)


if __name__ == "__main__":
    for case in SPECS:
        verify(case)
