"""Certified symbolic sets for accepted steps of adaptive Runge–Kutta controllers.

Run with Python 3.12 and python-flint 0.9.0. No floating calculation enters
an acceptance test. See docs/frontier-steps-graphs.md for the argument.
"""

import argparse
import json
import sys
from itertools import combinations
from math import gcd
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.closures import steps_threshold as rk
from research.closures.steps_sinkhorn import dyadic, require


def ident(n):
    return Mat([[int(i == j) for j in range(n)] for i in range(n)])


def norm(A):
    return max(sum(abs(x) for x in r).upper() for r in A.tolist())


def abmat(a):
    return Mat(a.nrows(), a.ncols(), [abs(x) for x in a.entries()])


def scatter(a, b):
    return Mat(a.tolist() + b.tolist())


def bound(a):
    return Mat([[x.upper()] for x in a.entries()])


def vector(x):
    return Mat([[y] for y in x])


def delta(x, y):
    return vector([j - k for j, k in zip(x, y)])


def box(x, r):
    return [t + A(0, r) for t in x]


class Controller:
    """Forward interval derivatives. Every decision is strict on its box."""

    def __init__(self, row, c, dec=False):
        self.z, self.rho = map(dyadic, row["params"])
        self.sigma = A(9) / 10 if dec else dyadic(0.9)
        self.eta = A(1) / 5 if dec else dyadic(0.2)
        self.power = A(-1) / (2 * c)
        self.rc = [A(1), A(1), A(1) / 2, A(1) / 6]
        if c == 3:
            self.ec = [0] * 3 + [A(1) / 48, A(1) / 48]
        else:
            self.rc += [A(1) / 24, A(1) / 120, A(1) / 600]
            self.ec = [0] * 5 + [A(t) / 120000 for t in (97, -39, 5)]

    def step(self, x):
        rk.z = self.z
        q, p, h = rk.variables(x, 0)
        require(h.x > 0, "proposal")
        y = [q, p]

        def trial(t):
            v = rk.pol(y, t, self.rc)
            e = rk.pol(y, t, self.ec)
            z = []
            for j, k, w in zip(y, v, e):
                a, b = abs(j), abs(k)
                require(a.x < b.x or a.x > b.x, "scale switch")
                scale = 1 + (a if a.x > b.x else b) * self.rho
                z.append(w / scale)
            return v, (z[0] * z[0] + z[1] * z[1]) / 2

        v, w = trial(h)
        require(w.x > 0, "zero error")
        factor = w**self.power * self.sigma
        if w.x < 1:
            require(factor.x < 10, "growth cap")
            out = v + [h * factor]
        else:
            require(w.x > 1, "error switch")
            require(factor.x > self.eta, "shrink cap")
            s = h * factor
            v, g = trial(s)
            require(0 < g.x < 1, "extra rejection")
            k = g**self.power * self.sigma
            require(k.x < 1 or k.x > 1, "cap switch")
            out = v + [s * k if k.x < 1 else s]
        return [r.x for r in out], Mat([list(r.d) for r in out])


def periodic(m, p):
    """Propose a dyadic reference loop. The later tests prove existence."""
    for it in range(5):
        seq = [m.step(x) for x in p]
        d = [delta(y, v) for y, (v, j) in zip(p[1:] + p[:1], seq)]
        if it and max(map(norm, d)) < eps / (16 * W):
            return p
        H = ident(3)
        z = vector([0, 0, 0])
        for (_, j), r in zip(seq, d):
            H = (j.mid() * H).mid()
            z = (j.mid() * z + r).mid()
        y = (ident(3) - H).inv() * z
        new = []
        for x, (_, j), r in zip(p, seq, d):
            new.append([(a - b).mid() for a, b in zip(x, y.entries())])
            y = (j.mid() * y + r).mid()
        p = new
    raise ValueError("periodic refinement")


def normal(X):
    """A dyadic frame from a convenient pivot. Accuracy affects speed only."""
    m = X.nrows()
    candidates = [
        Mat([[X[i, j] for j in I] for i in range(m)]) for I in combinations(range(3), m)
    ]
    P = max(candidates, key=lambda A: abs(A.det()).upper())
    return (P.inv() * X).mid()


class Linear:
    """A finite, exactly invertible comparison recurrence.

    Rows a and b are coordinates used from the left and right, respectively.
    In these coordinates the model drops the off-diagonal blocks of the
    derivative. Storing only small matrices avoids a dense inverse.
    """

    def __init__(self, seq, frame):
        self.frame = frame
        s, u = frame
        self.n = len(seq)
        D = [J.mid() for f, J in seq]
        a = [s]
        b = [u]
        for J in D:
            a.append(normal(a[-1] * J.inv()))
        for J in D[::-1]:
            b.append(normal(b[-1] * J))
        b = b[::-1]
        self.a = a
        self.b = b
        self.mode = [scatter(y, z) for y, z in zip(a, b)]
        self.inv = [x.inv() for x in self.mode]
        self.left = []
        self.right = []
        self.jac = []
        r = s.nrows()
        h = u.nrows()
        for i, J in enumerate(D):
            T = self.mode[i + 1] * J * self.inv[i]
            P = Mat([[T[j, k] for k in range(r)] for j in range(r)])
            Q = Mat([[T[j + r, k + r] for k in range(h)] for j in range(h)])
            self.left.append(P)
            self.right.append(Q.inv())
            ideal = Mat(
                [
                    [T[j, k] if (j < r) == (k < r) else 0 for k in range(3)]
                    for j in range(3)
                ]
            )
            self.jac.append(self.inv[i + 1] * ideal * self.mode[i])

    def correct(self, x, res):
        """Preliminary center refinement, outside the acceptance tests."""
        y = [res[0]]
        for j, L in enumerate(self.left):
            y.append((L * y[-1] + self.a[j + 1] * res[j + 2]).mid())
        z = [res[1]]
        for j in range(self.n - 1, -1, -1):
            z.append((self.right[j] * (z[-1] - self.b[j + 1] * res[j + 2])).mid())
        new = []
        for v, H, s, u in zip(x, self.inv, y, z[::-1]):
            e = (H * scatter(s, u)).entries()
            new.append([(a - b).mid() for a, b in zip(v, e)])
        return new

    def bounds(self):
        """Absolute coordinate gains for all inputs of weighted norm at most one.

        Bounds are accumulated for each prefix by doubling the span. Three
        different chunk boundaries help limit overestimation of interval sums.
        """

        def one_pass(transforms, inputs, first):
            m = transforms[0].nrows()
            force = vector([A(1) / W] * 3)
            mag = [vector([1] * m)]
            segments = list(range(first, len(transforms), chunk)) + [len(transforms)]
            for start, end in zip([0] + segments[:-1], segments):
                T = transforms[start:end]
                V = [abmat(x) * force for x in inputs[start:end]]
                k = 1
                while k < len(T):
                    V = V[:k] + [abmat(x) * v + m for x, v, m in zip(T[k:], V, V[k:])]
                    T = T[:k] + [x * y for x, y in zip(T[k:], T)]
                    k *= 2
                mag.extend(bound(abmat(t) * mag[start] + v) for t, v in zip(T, V))
            return mag

        def run(transforms, inputs):
            # Every pass is a valid bound, so take componentwise minima.
            candidates = [
                one_pass(transforms, inputs, k)
                for k in sorted({chunk, len(transforms) % chunk or chunk, chunk // 2})
            ]
            return [
                vector([min(v) for v in zip(*(m.entries() for m in cols))])
                for cols in zip(*candidates)
            ]

        y = run(self.left, self.a[1:])
        u = run(
            self.right[::-1], [Q * R for Q, R in zip(self.right, self.b[1:])][::-1]
        )[::-1]
        z = [scatter(a, b) for a, b in zip(y, u)]
        mag = [bound(abmat(H) * t) for H, t in zip(self.inv, z)]
        s, t = self.frame
        gain = max(
            norm(abmat(s * self.inv[-1]) * z[-1]), norm(abmat(t * self.inv[0]) * z[0])
        )
        return mag, gain


def residual(x, seq, frame, p):
    s, t = frame
    return [s * delta(x[0], p), t * delta(x[-1], p)] + [
        delta(y, v) for y, (v, j) in zip(x[1:], seq)
    ]


def refine(m, frame, x, p):
    for it in range(12):
        seq = [m.step(t) for t in x[:-1]]
        r = residual(x, seq, frame, p)
        e = max(max(map(norm, r[:2])), max(map(norm, r[2:])) * W)
        if e < eps / 8:
            return x
        L = Linear(seq, frame)
        x = L.correct(x, r)
    raise ValueError("refinement failed")


def verify(m, frame, x, repeat):
    """Weighted residual, boundary transfer and variation in a uniform tube."""
    seq = [m.step(t) for t in x[:-1]]
    err = max(norm(delta(y, v)) for y, (v, j) in zip(x[1:], seq))
    require(err < eps / (4 * W), ("defect", err))
    L = Linear(seq, frame)
    mags, gain = L.bounds()
    require(gain < A(1) / 5, ("gain", gain))
    require(max(map(norm, mags)) * eps < radius, "path bound")
    defect = []
    for i, (v, B, mag) in enumerate(zip(x, L.jac, mags)):
        _, J = m.step(box(v, radius.max(A("2e-13")) if repeat else radius))
        d = norm(abmat(J - B) * mag) * W
        defect.append(d)
    dmax = max(defect)
    require(dmax < A(1) / 8, ("Jacobian variation", dmax))
    return float(gain), float(dmax)


def nonsingular(J):
    P = J.mid().inv().mid()
    require(norm(ident(3) - P * J) < 1, "singular derivative")


def lower_gap(x, y):
    return max(abs(a - b).lower() for a, b in zip(x, y, strict=True))


def nondistinct(X, radius):
    """Enumerate possible box intersections by sorting exact dyadic centers."""
    indices = sorted(range(len(X)), key=lambda i: X[i][0])
    for n, i in enumerate(indices):
        for t in range(n + 1, len(indices)):
            j = indices[t]
            if X[j][0] - X[i][0] > 2 * radius:
                break
            if not (lower_gap(X[i], X[j]) > 2 * radius):
                yield i, j


def injection(m, paths, markers):
    """Distinguish loop codes, then rule out collisions of pasts."""
    current = [x for path in paths for x in path[:-1]]
    successors = [x for path in paths for x in path[1:]]
    p = paths[0][:-1]
    require(not list(nondistinct(p, radius)), "repeat phase collision")
    offset = len(p)
    for b, marker in zip(paths[1:], markers, strict=True):
        require(0 <= marker < len(b) - 1, "marker position")
        t = b[marker]
        sep = min(
            lower_gap(t, x) for j, x in enumerate(current) if j != offset + marker
        )
        offset += len(b) - 1
        require(sep > 2 * radius, ("unresolved marker", marker, sep))
    links = list(range(len(current)))

    def label(j):
        while links[j] != j:
            links[j] = links[links[j]]
            j = links[j]
        return j

    for i, j in nondistinct(successors, radius):
        links[label(i)] = label(j)
    # For each output component, check one convex hull of all inputs.
    groups = {}
    for i, t in enumerate(current):
        j = label(i)
        if j in groups:
            groups[j] = [x.union(y) for x, y in zip(groups[j], t)]
        else:
            groups[j] = t
    for i, u in groups.items():
        nonsingular(m.step(box(u, radius))[1])


def consequences(lengths, last_missing, entropy):
    """Check entropy and the exact conductor of least periods of the graph."""
    h = A(entropy)
    require(sum((-h * m).exp() for m in lengths) > 1, "entropy floor")
    require(sum((-(h + A("1e-8")) * m).exp() for m in lengths) < 1, "entropy ceiling")
    step = gcd(*lengths)
    mixed_lengths = {i + j for i, j in combinations(lengths, 2)}
    reachable = {0}
    last = 0
    for n in range(step, last_missing + lengths[0] + 1, step):
        if any(n - i in reachable for i in lengths):
            reachable.add(n)
        mixed = any(n - r in reachable for r in mixed_lengths)
        if not mixed and n not in lengths:
            last = n
        if n > last_missing:
            require(mixed, "period tail")
    require(last == last_missing, "largest missing length")
    print("GCD", step, "conductor", last + step, "entropy >", entropy, flush=True)


# Left and right reference repeats, binary exponents for residual and path
# radii, weight, proved loop lengths, last missing multiple, entropy floor.
SCHEDULE = {
    381: (
        2,
        5,
        34,
        29,
        256,
        [18, 252, 246, 256, 262, 278, 307, 338, 365],
        813,
        "0.01307675",
    ),
    883: (
        3,
        3,
        41,
        35,
        1024,
        [21, 273, 281, 289, 293, 300, 317, 319, 345],
        643,
        "0.01196979",
    ),
    335: (9, 6, 47, 39, 4096, [74, 1702, 1534, 1588, 1608, 1684], 11234, "0.00217214"),
    448: (
        8,
        10,
        58,
        47,
        8192,
        [33, 858, 855, 864, 873, 1010, 1028],
        3724,
        "0.00423527",
    ),
}


def points(rows):
    require(all(len(row) == 3 for row in rows), "state dimension")
    return [[dyadic(a) for a in row] for row in rows]


def switch_reference(tag, row, decimal):
    """Recover the center of the repeating left tail of the switch proof."""
    case = row["id"]
    prefix = "frontier-" if case == 381 else ""
    name = ROOT / f"records/{prefix}steps-switch-{case}.json"
    rk.solve(tag, row, name, decimal)
    data = json.loads(name.read_text(encoding="utf-8"))
    p = points(data["period"])
    L = points(data["frame"])
    # Repeat the three center corrections in steps_threshold.refine.
    p = p + [p[0]]
    B = rk.linear(p, False, L, True)
    for _ in range(3):
        r = rk.residual(p, False, L, p, p)
        r[:3] = [x - y for x, y in zip(p[0], p[-1])]
        p = rk.correction(p, B, r)
    return p[:-1]


def verify_case(no, decimal):
    global eps, radius, W, chunk
    left, right, e, r, W, lengths, last, entropy = SCHEDULE[no]
    chunk = lengths[0]
    tag = "23" if no in (381, 883) else "45"
    rows = json.loads(
        (
            ROOT / f"results/rk{tag}-controller/oscillator/render/analysis.json"
        ).read_text(encoding="utf-8")
    )["runs"]
    row = next(row for row in rows if row["id"] == no)
    print("Case", no, "decimal" if decimal else "binary64", flush=True)
    ref = switch_reference(tag, row, decimal)
    ctx.prec = 192
    eps = A(2) ** (-e)
    radius = A(2) ** (-r)
    m = Controller(row, int(tag[1]), decimal)
    data = json.loads(
        (ROOT / f"records/frontier-steps-{no}.json").read_text(encoding="utf-8")
    )
    require(data["case"] == no, "case")
    T = points(data["frame"])
    require(len(T) == 3 and abs(Mat(T).det()) > 0, "frame")
    frame = (Mat(T[:2]), Mat(T[2:]))
    p = periodic(m, points(data["period"]))
    require(len(ref) == len(p) == chunk, "reference period")
    require(
        any(
            max(norm(delta(x, y)) for x, y in zip(p, ref[i:] + ref[:i])) < A("1e-14")
            for i in range(len(ref))
        ),
        "switch anchor",
    )
    paths = [p + p[:1]]
    markers = []
    for record in data["paths"]:
        x = p * left + points(record["states"]) + p * right + p[:1]
        paths.append(refine(m, frame, x, p[0]))
        markers.append(record["marker"] + left * len(p))
    require([len(x) - 1 for x in paths] == lengths, "lengths")
    stats = []
    for i, x in enumerate(paths):
        for y in paths:
            for L in frame:
                gap = norm(L * delta(x[0], y[-1]))
                require(gap < eps / 2, ("join", gap))
        stats.append(verify(m, frame, x, i == 0))
        print("Checked loop", len(x) - 1, flush=True)
    injection(m, paths, markers)
    print("Maximum transfer and local variation", tuple(map(max, zip(*stats))))
    consequences(lengths, last, entropy)
    return row, m, frame, paths


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=SCHEDULE, help="Verify one case")
    parser.add_argument(
        "--safety", choices=("binary64", "decimal"), help="Verify one safety convention"
    )
    args = parser.parse_args()
    for no in [args.case] if args.case is not None else SCHEDULE:
        for dec in (
            (False, True) if args.safety is None else (args.safety == "decimal",)
        ):
            verify_case(no, dec)
