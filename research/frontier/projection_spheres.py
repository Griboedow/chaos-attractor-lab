"""Interval certificates for two sinks and five disjoint coded systems on the sphere maps."""
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/closures"))
from product import (A, Chart, E, I, Mat, Model, ZERO, col, ctx, dot, entropy,
                     exact, norm, op, point, refine, require)


class Sphere(Model):
    """Use the affine-score Gaussian mean, with a common exponential factor removed."""
    def __init__(self, number):
        source = ROOT / "results/soft-sphere/runs/soft-sphere-verification01/report.json"
        raw = json.loads(source.read_text())
        record = next(k for k in raw["cases"] if k["id"] == number)
        self.number, self.product = number, False
        self.b, tau = [exact(float.fromhex(x)) for x in record["parameter_hex"]]
        self.inv = 1/tau
        self.sites = [col([exact(float.fromhex(t)) for t in y]) for y in record["point_hex"]]

    def mean(self, x):
        center = x.mid()
        delta = x - center
        anchor = super().mean(center)[0].mid()
        weights = []
        for t in self.sites:
            nominal = (t.transpose() * (2*center-t))[0, 0]
            offset = ((t-anchor).transpose() * delta)[0, 0]
            weights.append((self.inv * (nominal + 2*offset)).exp())
        total = sum(weights)
        require(total > 0, "Posterior denominator")
        mean = anchor + sum(((t-anchor)*w for t, w in zip(self.sites, weights)), ZERO) * (1/total)
        covariance = sum(((t-mean)*(t-mean).transpose()*w for t, w in zip(self.sites, weights)), E*0)
        return mean, covariance*(2*self.inv/total)

    def surface(self, v):
        radius = dot(v.entries(), v.entries()).sqrt()
        require(radius > 0, "Sphere normalization")
        unit = v*(1/radius)
        return unit, (E-unit*unit.transpose())*(1/radius)


def matrix(rows):
    return Mat([list(map(exact, row)) for row in rows])


def separate(groups, gap):
    for left, right in combinations(groups, 2):
        for x in left:
            for y in right:
                require(any(abs(v) > gap for v in (x-y).entries()), "Insufficient coordinate gap")


def sinks(model, data):
    groups = []
    require(len(data) == 2, "Sink count")
    for item in data:
        c = refine(model, item["seed"], 2).mid()
        basis = matrix(item["basis"])
        inverse = basis.inv()
        radius = A("1e-5")
        box = c + basis*col([A(0, radius)]*3)
        f = model.evaluate(c, 2)[0]
        j = model.evaluate(box, 2)[1]
        lip = op(inverse*j*basis)
        require(lip < A("0.999") and norm(inverse*(f-c)) + lip*radius < radius, "Sink inclusion")
        image = model.evaluate(box, 1)[0]
        separate([[box], [image]], A("0.1"))
        groups.append([box, image])
        print("Case 155, period two, return norm below", lip)
    return groups


class Recorder(Chart):
    """Retain the return enclosures to test separation from other compact sets."""
    def __init__(self, model, data):
        self.boxes = []
        super().__init__(model, data)

    def check(self, x, steps, target, delta, radius=None):
        bound, lip = super().check(x, steps, target, delta, radius)
        box = x + self.B*col([A(0, bound)]*3)
        self.boxes.append(box)
        for j in range(1, steps):
            self.boxes.append(self.model.evaluate(box, j)[0])
        return bound, lip


def source(model, data):
    if model.number == 155:
        short, long, escape, rate, dim = 1, 7, 21, "0.22747", "0.12"
    else:
        short, long, escape, rate, dim = 2, 12, 10, "0.12545", "0.10"
    chart = Recorder(model, data)
    require(chart.period == short and len(data["snap"])*short == long, "Return lengths")
    require((len(data["pole"])-1)*short == escape, "Singular path length")
    lip = chart.chain(data["snap"])
    boxes = list(chart.boxes)
    chart.chain(data["pole"], ZERO)
    require(chart.local**A(dim) + lip**A(dim) < 1, "Hausdorff dimension estimate")
    entropy(short, long, rate)
    print(f"Case {model.number}, entropy > {rate}, dimension < {dim}, singular input after {escape}")
    return boxes


def saddle(model, data, length):
    """Use the affine-box edge tests in product-closures.md with one short self-loop."""
    centers = [point(x) for x in data["points"]]
    bases = [matrix(row) for row in data["frames"]]
    cube = col([A(0, 1)]*3)
    boxes = [x+g*cube for x, g in zip(centers, bases, strict=True)]
    require(len(boxes) == length and 0 < data["marker"] < length, "Saddle loop")
    for i, box in enumerate(boxes):
        y = model.evaluate(centers[i], 1)[0]
        j = model.evaluate(box, 1)[1]
        for target in ([0, 1] if i == 0 else [(i+1) % length]):
            inverse = bases[target].inv()
            err = inverse*(y-centers[target])
            linear = inverse*j*bases[i]
            d = linear[0, 0].mid()
            linear[0, 0] -= d
            residual = [(err[k, 0].abs_upper() + sum(linear[k, l].abs_upper() for l in I)).upper()
                        for k in I]
            require(residual[0]+1 < abs(d) and max(residual[1:]) < 1, "Saddle crossing")
    k = data["marker"]
    separate([[boxes[k]], boxes[:k]+boxes[k+1:]], A("0.05"))
    rate = "0.09060" if length == 27 else "0.10160"
    entropy(1, length, rate)
    print(f"Case 251, saddle loop length {length}, entropy > {rate}")
    return boxes


def main():
    ctx.prec = 220
    data = json.loads((ROOT / "records/frontier-projection-spheres.json").read_text())
    for case in (155, 251):
        model = Sphere(case)
        row = data[str(case)]
        groups = [source(model, row["source"])]
        if case == 155:
            groups.extend(sinks(model, row["sinks"]))
        else:
            for block, length in zip(row["saddles"], [27, 23, 23], strict=True):
                groups.append(saddle(model, block, length))
        separate(groups, A("0.01"))
        print(f"Case {case}, verified pairwise separation")


if __name__ == "__main__":
    main()
