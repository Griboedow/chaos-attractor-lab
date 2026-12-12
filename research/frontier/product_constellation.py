"""Branch graphs in two traps and short-loop checks for 16 earlier subsystems.

Use python-flint 0.9.0. The independent trap and earlier branch verifiers must also pass.
"""
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / "research/closures")]
from product import A, Chart, I, Mat, Model, col, ctx, exact, point, require  # noqa: E402
from projection_return import CYCLES  # noqa: E402
from projection_scroll import FAN_BASES  # noqa: E402


def graph(lengths, markers):
    """Directed cycles through the common vertex 0, with one marker per long loop."""
    n = 1 + sum(t-1 for t in lengths)
    require(len(markers) == len(lengths)-1, "Marker count")
    targets = [[] for _ in range(n)]
    start = 1
    for i, length in enumerate(lengths):
        end = start+length-1
        if i:
            require(start <= markers[i-1] < end, "Marker outside its loop")
        vertices = [0, *range(start, end), 0]
        for u, v in zip(vertices[:-1], vertices[1:], strict=True):
            targets[u].append(v)
        start = end
    return targets


def read(name):
    return json.loads((ROOT / "records" / name).read_text())


def proposals(file, extra=()):
    data = read(file)
    if extra:
        # Widen the original two-loop frames by column scaling. The rounded
        # binary64 factors are read as exact reals. Test the new graph afresh.
        scales = read("frontier-product-29-weights.json")
        for row, scale in zip(data, scales, strict=True):
            require(len(scale) == 3 and all(s > 0 for s in scale), "Invalid column scaling")
            for k in range(3, 12):
                row[k] = exact(row[k])*exact(scale[k % 3])
        for n in extra:
            loop = read(f"frontier-product-29-{n}.json")
            require(len(loop) == n-1, "Loop size")
            data.extend(loop)
    return data


def periods(lengths, threshold, count, cycles):
    """Verify all shorter periods and one complete block of even residues."""
    require(len(set(lengths)) == len(lengths) and all(t >= 2 and t % 2 == 0 for t in lengths),
            "Invalid loop lengths")
    stop = threshold + lengths[0]
    mixed = {a+b for a in lengths for b in lengths if a != b}
    for k in range(2, stop, 2):
        if k in mixed:
            mixed.update(k+t for t in lengths)
    spectrum = set(lengths) | mixed
    require(threshold % 2 == 0 and threshold-2 not in spectrum, "Threshold not sharp")
    require(all(t in spectrum for t in range(threshold, stop, 2)), "Missing residue")
    require(len({t for t in spectrum if t < threshold}) == count, "Earlier period count")

    # Independent count by closed walks, then subtract all proper divisors.
    stop = max(stop, 1623)
    words = [1]
    points = [0]*stop
    for n in range(1, stop):
        words.append(sum(words[n-t] for t in lengths if t <= n))
        points[n] += sum(t*words[n-t] for t in lengths if t <= n)
        expected = n in spectrum or (n >= threshold and n % 2 == 0)
        require(points[n] >= 0 and points[n] % n == 0 and bool(points[n]) == expected,
                f"Period count mismatch at {n}")
        for j in range(2*n, stop, n):
            points[j] -= points[n]
    require(points[1622] == 1622*cycles, "Period 1622 cycle count")


def verify(case, data, center, lengths, markers, margin, gap, short_gap, limit, rate,
           threshold, count, min_det, cycles):
    model = Model(case)
    targets = graph(lengths, markers)
    require(len(data) == len(targets) and all(len(row) == 12 for row in data), "Graph size")
    # Three coordinates followed by the 3x3 matrix in row-major order.
    centers = [col(list(map(exact, row[:3]))) for row in data]

    def lift(x):
        return x if isinstance(x, A) else exact(x)

    frames = [Mat([list(map(lift, row[k:k+3])) for k in (3, 6, 9)]) for row in data]
    cube = col([A(0, 1)] * 3)
    boxes = [x + g*cube for x, g in zip(centers, frames, strict=True)]
    require(A(margin) < A(2)**-16, "Admission radius")
    require(all(abs(boxes[0][i, 0] - exact(center[i])) < A(margin) for i in I),
            "First box leaves the prescribed neighborhood")
    limit = A(limit)
    require(0 < limit < 1, "Invalid contraction bound")
    for i, box in enumerate(boxes):
        J = model.evaluate(box, 1)[1]
        require(abs(J.det()) > A(min_det), f"Singular derivative at {i}")
        y = model.evaluate(centers[i], 1)[0]
        for marker in markers:
            if i != marker:
                require(any(abs(box[k, 0] - boxes[marker][k, 0]) > A(gap) for k in I),
                        f"Marker overlap at {i}")
        if i < lengths[0]:
            for j in range(i):
                require(any(abs(box[k, 0] - boxes[j][k, 0]) > A(short_gap) for k in I),
                        f"Short-loop overlap at {i} and {j}")
        for j in targets[i]:
            inverse = frames[j].inv()
            t = inverse*(y-centers[j])
            H = inverse*J*frames[i]
            d = H[0, 0].mid()
            H[0, 0] -= d
            bounds = [t[k, 0].abs_upper() + sum(H[k, l].abs_upper() for l in I) for k in I]
            require(bounds[0]+1 < limit*abs(d) and bounds[1] < limit and bounds[2] < limit,
                    f"Failed crossing at {i} to {j}")
    h = A(rate)
    require(h > 0 and sum((-h*t).exp() for t in lengths) > 1, "Entropy comparison")
    periods(lengths, threshold, count, cycles)
    print(f"Case {case}, {len(lengths)} loops, entropy > {rate}, {sum(lengths)} edges checked")
    print(f"Every even period from {threshold}, {count} earlier least periods in the subsystem")


def earlier_phases():
    """Supplement the independent checks in research/closures/product.py."""
    data = read("product-branches.json")
    saddle = {489: (1, 47), 516308: (5, 75), 1483: (5, 163), 301027: (10, 103)}
    expanding = {
        6: (2, 50), 7: (2, 42), 29: (6, 306), 988: (1, 6), 370279: (7, 224),
        394727: (2, 104), 409700: (2, 462), 1291273: (1, 14), 2189166: (1, 141),
        2298665: (2, 1092), 6583985: (2, 112), 6616162: (2, 106),
    }
    for case, (s, length) in (saddle | expanding).items():
        row, model = data[str(case)], Model(case)
        if case in expanding:
            chart = Chart(model, row)
            require(chart.period == s and len(row["snap"])*s == length, "Loop lengths")
            base = chart.c + chart.B*col([A(0, chart.radius)]*3)
            phases = [base] + [model.evaluate(base, j)[0] for j in range(1, s)]
        else:
            cube = col([A(0, 1)]*3)
            boxes = [point(x) + Mat([list(map(exact, r)) for r in g])*cube
                     for x, g in zip(row["points"], row["frames"], strict=True)]
            require(len(boxes) == s+length-1, "Graph size")
            for box in boxes:
                require(abs(model.evaluate(box, 1)[1].det()) > A("0.001"),
                        f"Case {case} derivative")
            phases = boxes[:s]
        for i, x in enumerate(phases):
            for y in phases[:i]:
                require(any(abs(a) > A("0.06") for a in (x-y).entries()),
                        f"Case {case} short-loop overlap")
    print("16 earlier two-loop systems, short phases separated and saddle determinants verified")


def main():
    ctx.prec = 220
    earlier_phases()
    center = [0.8790253749404995, 0.15729216748906086, 0.4424491162385672]
    require(any((n, lag, p) == (86, 6, center) for n, lag, p, _ in CYCLES),
            "Missing Case 29 admission test")
    base = "frontier-product-constellation.json"
    verify(29, proposals(base), center,
           [86, 418], [324], "0.000001", "0.041", "0.014", "0.9981", "0.0033274",
           17976, 4370, "0.03", 1)
    extra = [394, 442, 444, 606, 644]
    verify(29, proposals(base, extra), center, [86, 418, *extra],
           [312, 703, 1158, 1566, 2030, 2637],
           "0.000006", "0.002", "0.014", "0.9981", "0.0058188", 1622, 250, "0.0007", 31)
    center = [0.8476447487170332, 0.7496691437653211, 0.3442003231571107]
    require((1, center) in FAN_BASES, "Missing Case 370279 admission test")
    verify(370279, proposals("frontier-product-370279.json"), center,
           [10, 68, 72, 74, 76, 88, 90, 92, 94, 98, 100],
           [48, 105, 186, 273, 334, 429, 520, 619, 704, 817],
           "0.000011", "0.002", "0.042", "0.999", "0.0410215", 82, 6, "0.0027",
           97195593591008508214340201)


if __name__ == "__main__":
    main()
