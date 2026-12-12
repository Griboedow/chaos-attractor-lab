"""Certified inverse branches and regular-domain obstructions for archived posterior maps.

Run from any directory with Python 3.11+ and python-flint 0.9.0.
No numerical search, sampling, or NumPy dependency is involved in verification.
"""
import json
from pathlib import Path

from flint import arb as A, arb_mat as Mat, ctx

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"
TORUS = RESULTS / "shape_search_20261121/projection"
I = range(3)
E = Mat([[int(i == j) for j in I] for i in I])
ZERO = Mat([[0], [0], [0]])


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def col(x):
    return Mat([[v] for v in x])


def point(xs):
    require(len(xs) == 3, "Wrong dimension")
    return col([A(x) for x in xs])


def exact(x):
    """Lift the recorded binary64, not a decimal idealization."""
    n, d = float(x).as_integer_ratio()
    return A(n) / d


def norm(v):
    return sum(x.abs_upper() ** 2 for x in v.entries()).sqrt().upper()


def op(M):
    H = M.transpose() * M
    return max(sum(v.abs_upper() for v in row).upper() for row in H.tolist()).sqrt().upper()


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def diag(x):
    return Mat([[x[i] if i == j else 0 for j in I] for i in I])


def tube(x, radius):
    s, t, z = x.entries()
    rho = (s*s+t*t).sqrt()
    require(rho > 0, "Axis")
    c = col([s/rho, t/rho, 0])
    H = (diag([1, 1, 0]) - c*c.transpose()) * (1/rho)
    d = x-c
    ell = dot(d.entries(), d.entries()).sqrt()
    require(ell > 0, "Centerline")
    u = d*(1/ell)
    J = H + (E-u*u.transpose())*(E-H)*(radius/ell)
    return c+u*radius, J, (ell-radius)**2, u.transpose()*(2*(ell-radius))


class Model:
    def __init__(self, number):
        self.number = number
        self.product = number in (6, 7, 489, 988)
        if number == 1483:
            path = RESULTS / "raar-circles/render/analysis.json"
            row = next(t for t in json.loads(path.read_text())["runs"] if t["id"] == number)
            self.b, self.second_radius, angle, *center = map(exact, row["params"])
            self.center = col(center)
            direction = col([0, angle.cos(), angle.sin()])
            self.plane = diag([1, 0, 0]) + direction*direction.transpose()
            return
        if number == 29:
            path = RESULTS / "soft-constellations/runs/soft-constellation-long01/report.json"
            row = next(u for u in json.loads(path.read_text())["cases"] if u["id"] == number)
            self.b, tau = [exact(float.fromhex(s)) for s in row["parameter_hex"]]
            self.inv = 1/tau
            self.sites = [col([exact(float.fromhex(v)) for v in x]) for x in row["point_hex"]]
            self.linked = False
            return
        if self.product:
            if number in (6, 7):
                path = RESULTS / "product-highorder/selected-summary.json"
                d = next(u for u in json.loads(path.read_text())["displayed_inputs"] if u["id"] == number)
                self.b, self.inv = exact(d["beta"]), 1/exact(d["tau"])
                self.levels = [[exact(x) for x in row] for row in d["levels"]]
            else:
                path = RESULTS / "product-alphabet/selected-summary.json"
                v = next(u for u in json.loads(path.read_text())["cases"] if u["id"] == number)["verification"]
                self.b, tau = [exact(float.fromhex(s)) for s in v["parameter_hex"]]
                self.inv = 1/tau
                self.levels = [[exact(float.fromhex(x)) for x in row] for row in v["level_hex"]]
            return
        folders = (TORUS, TORUS / "three", TORUS.parent / "extension/projection/cases")
        path = next(p for d in folders if (p := d / f"case-{number}.json").exists())
        rec = json.loads(path.read_text())
        require(rec["case"] == number, "Case mismatch")
        d = rec["parameters"]
        self.b, self.inv = exact(d["beta"]), exact(d["inv_tau"])
        self.radius = exact(d["tube_radius"])
        require(0 < self.radius < 1, "Invalid torus")
        self.sites = [col(list(map(exact, row))) for row in d["sites"]]
        self.linked, self.mix = d.get("second_ring", False), exact(d.get("mix_temperature", 0))
        self.S = diag([exact(x) for x in d.get("scales", [1, 1, 1])])
        self.L = self.S.inv()
        self.warp = exact(d.get("warp", 0))

    def scalar(self, index, s):
        levels = self.levels[index]
        weights = [(-self.inv*(s-v)**2).exp() for v in levels]
        total = sum(weights)
        require(total > 0, "Posterior")
        mean = dot(weights, levels)/total
        variance = sum(w*(v-mean)**2 for w, v in zip(weights, levels))/total
        return mean, 2*self.inv*variance

    def mean(self, x):
        if self.number == 1483:
            v = self.plane*(x-self.center)
            rho = dot(v.entries(), v.entries()).sqrt()
            require(rho > 0, "Second circle axis")
            u = v*(1/rho)
            return (self.center + u*self.second_radius,
                    (self.plane-u*u.transpose())*(self.second_radius/rho))
        if self.product:
            means, ds = zip(*(self.scalar(i, s) for i, s in enumerate(x.entries())))
            return col(means), diag(ds)
        # Affine scores drop the common term -q ||x||².
        weights = []
        for u in self.sites:
            weights.append((self.inv * (u.transpose()*(x*2-u))[0, 0]).exp())
        total = sum(weights)
        require(total > 0, "Posterior")
        m = sum((u*w for u, w in zip(self.sites, weights)), ZERO) * (1/total)
        H = sum(((u-m)*(u-m).transpose()*w for u, w in zip(self.sites, weights)), E*0)
        return m, H*(2*self.inv/total)

    @staticmethod
    def shear(x, w):
        a, b, z = x.entries()
        if w == 0:
            return x, E
        return col([a, b, z+w*(a*a-b*b)]), Mat([[1, 0, 0], [0, 1, 0], [2*w*a, -2*w*b, 1]])

    def surface(self, v):
        if self.number in (29, 1483):
            a, b, _ = v.entries()
            rho = (a*a+b*b).sqrt()
            require(rho > 0, "Axis")
            u = col([a/rho, b/rho, 0])
            return u, (diag([1, 1, 0])-u*u.transpose())*(1/rho)
        if self.product:
            l = dot(v.entries(), v.entries()).sqrt()
            require(l > 0, "Normalization pole")
            u = v*(1/l)
            return u, (E-u*u.transpose())*(1/l)
        x, Lin = self.shear(self.L*v, -self.warp)
        p, J, a, g = tube(x, self.radius)
        if self.linked:
            T = Mat([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
            c = col([1, 0, 0])
            r, K, d, h = tube(T*(x-c), self.radius)
            r, K, h = c+T*r, T*K*T, h*T
            if self.mix > 0:
                u = 1/(1+((a-d)/self.mix).exp())
                J = J*u + K*(1-u) + (p-r)*(h-g)*(u*(1-u)/self.mix)
                p = p*u+r*(1-u)
            elif d < a:
                p, J = r, K
            else:
                require(a < d, "Unresolved switch")
        p, Lout = self.shear(p, self.warp)
        return self.S*p, self.S*Lout*J*Lin*self.L

    def evaluate(self, x, steps):
        """steps=0 denotes the unnormalized reflected vector V."""
        D = E
        for _ in range(max(1, steps)):
            m, H = self.mean(x)
            v, G = m*2-x, H*2-E
            if steps == 0:
                return v, G
            p, J = self.surface(v)
            L = (E+J*G)*self.b + H*(1-2*self.b)
            D = L*D
            if steps > 2:
                # Mean-value enclosure reduces wrapping on the longer periods.
                mid = x.mid()
                x = self.evaluate(mid, 1)[0] + L*(x-mid)
            else:
                x = (x+p)*self.b+m*(1-2*self.b)
        return x, D


def refine(model, seed, steps, target=None):
    """Optional midpoint Newton corrections. No trust in the proposal."""
    x = point(seed)
    for _ in range(7):
        y, J = model.evaluate(x, steps)
        if target is None:
            v, J = y-x, J-E
        else:
            v = y-target
        if norm(v) < A("1e-45"):
            break
        x = (x-J.solve(v)).mid()
    return x


class Chart:
    def __init__(self, model, record):
        self.model = model
        self.period = record["period"]
        self.marker = record.get("marker", 1)
        require(type(self.period) is int and 1 <= self.period <= 10, "Period")
        self.B = Mat([list(map(exact, row)) for row in record["basis"]])
        self.Bi = self.B.inv()
        self.c = refine(model, record["base"], self.period)
        self.radius = A(record["radius"]).upper()
        require(0 < self.radius < 1, "Radius")
        self.local = self.check(self.c, self.period, self.c, self.radius, self.radius)[1]
        require(self.local < 1, "Local contraction")

    def check(self, x, steps, target, delta, radius=None):
        value, j = self.model.evaluate(x, steps)
        C = (self.Bi*j*self.B).inv().mid()
        correction = norm(C * self.Bi * (value-target))
        linear = (correction + op(C)*delta).upper()
        if radius is None:
            radius = (linear*A("1.0001")+A("1e-42")).upper()
        for _ in range(12):
            domain = x + self.B*col([A(0, radius)]*3)
            _, J = self.model.evaluate(domain, steps)
            q = op(E - C*self.Bi*J*self.B)
            require(q < 1, f"Derivative variation {float(q)}")
            if linear + q*radius < radius:
                return radius, (op(C)/(1-q)).upper()
            require(x is not self.c, "Local inclusion")
            radius = (linear*A("1.0001")/(1-q)+A("1e-42")).upper()
        raise ArithmeticError("Inverse inclusion")

    def chain(self, seeds, pole=None):
        # The source branch is z -> g(z). Each block of the excursion maps
        # a target ball onto a subset of a ball around the preceding iterate.
        target, delta, lip = self.c, self.radius, A(1)
        if pole is not None:
            target, delta = pole, A(0)
        levels = [(target, delta)]
        for i, seed in enumerate(seeds):
            s = 0 if i == 0 and pole is not None else self.period
            x = refine(self.model, seed, s, target)
            delta, bound = self.check(x, s, target, delta)
            lip = (lip*bound).upper()
            target = x
            levels.append((x, delta))
        require(norm(self.Bi*(target-self.c)) + delta < self.radius, "Return inclusion")
        if pole is None:
            require(len(seeds) > 1 and lip < 1, "Noncontracting excursion")
            # Compare the marker with all other blocks and the base.
            i = self.marker
            require(type(i) is int and 0 < i < len(seeds), "Invalid marker")
            marker, r = levels[i]
            for z, rho in levels[:i] + levels[i+1:]:
                v = self.Bi*(marker-z)
                require(any(abs(u) > r+rho for u in v.entries()), "Marker overlaps")
            for z, rho in levels[1:] + [(self.c, self.radius)]:
                box = z + self.B*col([A(0, rho)]*3)
                for j in range(1, self.period):
                    image = self.model.evaluate(box, j)[0]
                    v = self.Bi*(marker-image)
                    require(any(abs(u) > r for u in v.entries()), "Intermediate marker overlap")
        return lip


def pole_target(model, values):
    v = point(values)
    if model.product:
        require(all(x == 0 for x in v.entries()), "Wrong normalization target")
    elif not model.linked:
        x, y, _ = v.entries()
        require(x == 0 and y == 0, "Wrong axis")
    elif model.number == 2189166:
        x, y, z = v.entries()
        require(x == 1 and z == 0 and y > 1 and model.mix > 0, "Blended second axis")
    else:
        require(model.number == 1291273 and values == ["15/17", "-8/17", "0"], "Wrong centerline")
        require(model.radius < A("1/2"), "Linked torus overlap")
    return v


def entropy(short, long, rate):
    h = A(rate)
    require(0 < h and (-short*h).exp() + (-long*h).exp() > 1, "Entropy comparison")


def cohort(model, endpoints):
    path = RESULTS / "product-alphabet/runs/product-alphabet-cohort01/report.json"
    starts = json.loads(path.read_text())["starts"]
    require(len(starts) == 33, "Incomplete cohort")
    center = point(["-0.6808918162", "-0.3233120860", "-0.0340069138"])
    radius = A("0.001").upper()
    box = center+col([A(0, radius)]*3)
    q = op(model.evaluate(box, 1)[1])
    require(q < A("0.83") and norm(model.evaluate(center, 1)[0]-center)+q*radius < radius,
            "No sink")
    regular = {0, 1, 5, 8, 9, 12, 13, 16, 17, 21, 25, 29, 32}
    with ctx.workprec(800):
        fresh = Model(489)
        for i, seed in enumerate(starts):
            x = col(list(map(exact, seed)))
            for n in range(37):
                if i in regular:
                    if all(a < v*100 < b for v, (a, b) in zip(x.entries(), endpoints)):
                        require(n <= 6, "Late entrance")
                        break
                elif norm(x-center) < radius:
                    break
                x = fresh.evaluate(x, 1)[0]
            else:
                raise ArithmeticError(f"Unresolved start {i}")


def arches(data):
    model = Model(489)
    endpoints = [(56, 102), (-121, -19), (-41, -1)]

    def inside(x, slack=0):
        for v, (a, b) in zip(x.entries(), endpoints, strict=True):
            require(v*1000 > 10*a+slack and v*1000 < 10*b-slack, "Outside arches trap")

    # Enclose the marginal means by monotonicity on 2,400 slabs per axis.
    n = 2400
    slabs = [[] for _ in I]
    for j, (a, b) in enumerate(endpoints):
        for i in range(n):
            x0 = A((n-i)*a+i*b)/(100*n)
            x1 = A((n-i-1)*a+(i+1)*b)/(100*n)
            x = x0.union(x1)
            mean = model.scalar(j, x0)[0].union(model.scalar(j, x1)[0])
            v = 2*mean-x
            slabs[j].append((x*model.b+mean*(1-2*model.b), v, v*v))
    ranges = [min(u[2].lower() for u in row).union(max(u[2].upper() for u in row))
              for row in slabs]
    require(sum(ranges) > A("1/10"), "Possible normalization pole")
    images = []
    for i, row in enumerate(slabs):
        vv = sum(r for j, r in enumerate(ranges) if i != j)
        require(vv > 0, "Cross-section vanished")
        bounds = []
        for t, v, _ in row:
            lo, hi = v.lower(), v.upper()
            a = lo/(lo*lo+(vv.lower() if lo < 0 else vv.upper())).sqrt()
            b = hi/(hi*hi+(vv.upper() if hi < 0 else vv.lower())).sqrt()
            bounds.append(t+model.b*a.union(b))
        images.append(min(y.lower() for y in bounds).union(max(y.upper() for y in bounds)))
    inside(col(images), 2)
    start = col([A("0.317").union(exact(.317)), A("-0.211").union(exact(-.211)),
                 A("0.419").union(exact(.419))])
    inside(model.evaluate(start, 3)[0])
    cohort(model, endpoints)

    crossing(model, data, 1, 47, inside)
    print(f"489: strict trap entered by step 3, entropy > {data['entropy']}")


def veil(data):
    center = point(json.loads((TORUS / "cycles/cycles-516308.json").read_text())["cycles"][0]["center"])

    def inside(x):
        require(norm(x-center) < A("1e-8"), "Outside verified cycle neighborhood")

    crossing(Model(516308), data, 5, 75, inside)
    print(f"516308: entropy > {data['entropy']} in the projection trap")


def circles(data):
    cycles = json.loads((ROOT / "records/projection-circle-cycles.json").read_text())
    require(cycles["case"] == 1483, "Wrong circle pair")
    center = point(next(c for c in cycles["cycles"] if c["period"] == 5)["center"])

    def inside(x):
        require(norm(x-center) < A("3e-6"), "Outside verified cycle neighborhood")

    crossing(Model(1483), data, 5, 163, inside)
    print(f"1483: circle pair entropy > {data['entropy']}")


def scrolls(data):
    crossing(Model(301027), data, 10, 103)
    print(f"301027: saddle subsystem entropy > {data['entropy']}")


def crossing(model, data, short, long, inside=None):
    # Two loops, sharing vertex zero only as an abstract graph.
    n = long + short - 1
    X = [point(x) for x in data["points"]]
    G = [Mat([list(map(exact, row)) for row in mat]) for mat in data["frames"]]
    require(len(X) == len(G) == n, "Wrong graph size")
    cube = col([A(0, 1)]*3)
    boxes = []
    for i in range(n):
        box = X[i]+G[i]*cube
        if inside is not None and (i == 0 or model.number == 489):
            inside(box)
        boxes.append(box)
        J = model.evaluate(box, 1)[1]
        y = model.evaluate(X[i], 1)[0]
        edges = [1 % short, short] if i == 0 else [0 if i+1 in (short, n) else i+1]
        for j in edges:
            W = G[j].inv()
            t = W*(y-X[j])
            H = W*J*G[i]
            d = H[0, 0].mid()
            H[0, 0] -= d
            # R is a Lipschitz bound plus the center error. Take absolute
            # values separately, including the radius of every matrix entry.
            R = [(t[k, 0].abs_upper() + sum(H[k, l].abs_upper() for l in I)).upper()
                 for k in I]
            require(R[0]+1 < abs(d) and R[1] < 1 and R[2] < 1, f"Bad crossing {i} to {j}")
    marker = {489: 19, 516308: 25, 1483: 39, 301027: 63}[model.number]
    for i in range(n):
        if i == marker:
            continue
        if model.number == 489:
            require(boxes[marker][1, 0] < A("-0.68") and boxes[i][1, 0] > A("-0.64"),
                    f"Marker overlap {i}")
        elif model.number == 301027:
            require(abs(boxes[marker][1, 0]-boxes[i][1, 0]) > A("0.2"), f"Marker overlap {i}")
        else:
            gap = A("0.4") if model.number == 1483 else A("0.018")
            require(abs(boxes[marker][0, 0]-boxes[i][0, 0]) > gap, f"Marker overlap {i}")
    entropy(short, long, data["entropy"])


def main():
    ctx.prec = 220
    data = json.loads((ROOT / "records/product-branches.json").read_text(encoding="utf-8"))
    pole_cases = {6, 7, 29, 988, 370279, 1291273, 394727, 2189166, 409700, 6583985, 6616162}
    expected = pole_cases | {2298665}
    require(set(data) == {str(i) for i in expected | {489, 516308, 1483, 301027}}, "Case mismatch")
    arches(data["489"])
    veil(data["516308"])
    circles(data["1483"])
    scrolls(data["301027"])
    for i in sorted(expected):
        row = data[str(i)]
        model = Model(i)
        chart = Chart(model, row)
        lip = chart.chain(row["snap"])
        require(chart.local**3 + lip**3 < 1, "No volume contraction")
        length = len(row["snap"])*chart.period
        entropy(chart.period, length, row["entropy"])
        message = f"{i}: inverse returns {chart.period} and {length}, entropy > {row['entropy']}"
        if i in pole_cases:
            require(len(row["pole"]) >= 2, "Empty pole path")
            chart.chain(row["pole"], pole_target(model, row["singular"]))
            message += f", singularity after {(len(row['pole'])-1)*chart.period} steps"
        print(message)


if __name__ == "__main__":
    main()
