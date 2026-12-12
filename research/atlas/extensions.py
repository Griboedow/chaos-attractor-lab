"""Recheck the inequalities in docs/attraction-extensions.md with rationals."""
from fractions import Fraction as Q
import json
from math import ceil, exp, floor
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[2]
EQUATIONS = json.loads((ROOT / "records/portrait-equations.json").read_text(
    encoding="utf-8"))["equations"]


def require(test, label):
    if not test:
        raise ValueError(f"Unverified: {label}")


def exp_bound(x, upper=False):
    """Enclose exp(x) using |x/16| <= 1, Taylor order 20 and a geometric tail."""
    require(abs(x) <= 16, "exponential input")
    if x < 0:
        return 1 / exp_bound(-x, not upper)
    t = Q(x) / 16
    term = total = Q(1)
    for k in range(1, 21):
        term *= t / k
        total += term
    if upper:
        total += term * t / 21 / (1 - t / 22)
    scale = 10**17
    outward = ceil if upper else floor
    total = Q(outward(total * scale), scale)
    for _ in range(4):
        total = Q(outward(total * total * scale), scale)
    return total


def rows(study):
    """Parse the same tokens used by the README equation generator."""
    text = EQUATIONS["shapes-20261121-" + study]["exact"]
    for case, block in re.findall(r"Case (\d+)\n(.*?)(?=initial native|initial abundances)", text, re.S):
        yield int(case), [values.split(", ") for values in re.findall(r"= \[([^\]]+)\]", block)]


def box(t):
    """Enclose both the written decimal and its binary64 lift."""
    d = Q(t)
    h = Q(1, 10**12)
    require(abs(Q(float(t)) - d) < h, "binary64 parameter")
    return d - h, d + h


def recruits(tokens):
    (r, R), (a, A), (b, B), (c, C), (s, S) = map(box, tokens)
    require(0 < a < A and 0 < b < B and 0 < s < S < 1 and 0 < r < R, "positive")
    c, C = min(c, 1 - A - B), max(C, 1 - a - b)
    require(0 < c < C, "crowding")
    return r, R, a, A, b, B, c, C, s, S


def recruit_range(p, z, low, high):
    """Bound f(x,y,z) for fixed z and low <= x,y <= high."""
    r, R, a, A, b, B, c, C, s, S = p
    lo = 1 - (A + B) * high - C * z
    hi = 1 - (a + b) * low - c * z
    return (s * low + (1 - S) * z * exp_bound(min(r * lo, R * lo)),
            S * high + (1 - s) * z * exp_bound(max(r * hi, R * hi), True))


M = Q("0.00000001")
J = Q(".95"), Q("1.05")


def trap(p):
    r, R, a, A, b, B, c, C, s, S = p
    require(exp_bound(R - 1, True) < 4 * r * c, "upper trapping face")
    require((1-S) * exp_bound(r * (1 - 4 * (A+B) - C*M)) > 2, "growth near zero")
    for z in (M, 4):
        require(recruit_range(p, z, 0, 4)[0] > M, "lower trapping face")


def shell(p):
    r, R, a, A, b, B, c, C, s, S = p
    low, high = Q(".09"), Q(".79")
    require(low < s * high, "predecessor cutoff")
    for z in (low, high):
        require(recruit_range(p, z, 0, 4)[0] > J[1], "small branch exclusion")
    require(r * c * high > 1, "decreasing branch")
    require(recruit_range(p, J[0], *J)[0] > J[1], "inner left face")
    require(recruit_range(p, J[1], *J)[1] < J[0], "inner right face")
    x, y, z = map(box, (".59", "1.12", ".47"))
    require(M < min(x + y + z) and max(x + y + z) < 4 and
            x[0] > S * y[1] and y[0] > S * z[1] and low < x[0] < J[0],
            "interior history outside the hole")


# Prefix-free first returns, in backward time. 0 is the increasing branch.
WORDS = (
    "1", "011110111111111111111", "01110111110111111111111",
    "01110111111111111111111", "011110011110111111111111",
    "011110011111111111111111", "011110111110111111111111",
    "01111001110011111111111111", "01111001110111111111111111",
    "01111001111101111111111111", "01111011110011111111111111",
    "01111011110111111111111111",
)


def branch(p, x, y, z, high):
    """Certify a box of preimages (y,z,w) of (x,y,z)."""
    r, R, a, A, b, B, c, C, s, S = p
    require(x[0] > S * y[1], "positive inverse target")
    # Extrema in y of (x - sy) exp(ra y) occur at endpoints or its sole peak.
    lo = min((x[0] - S * t) * exp_bound(r * a * t + r * b * z[0] - R)
             for t in y) / (1 - s)
    t = min(y[1], max(y[0], x[1] / s - 1 / (R * A)))
    hi = (x[1] - s * t) * exp_bound(R * A * t + R * B * z[1] - r, True) / (1 - S)

    # Floating point only proposes decimal faces. Rational checks below
    # suffice independently of the guesses or implementation of libm.
    def propose(target):
        k = float(r * c)
        left, right = (1 / k, 4.) if high else (0., 1 / k)
        for _ in range(40):
            mid = (left + right) / 2
            if (mid * exp(-k * mid) < float(target)) != high:
                left = mid
            else:
                right = mid
        return left

    lv, hv = sorted(map(propose, (lo, hi)))
    scale = 10**5
    L = Q(floor(lv * scale) - 1, scale)
    U = Q(ceil(hv * scale) + 1, scale)
    require(M < L < U < 4, "inverse within trap")
    small, large = (U, L) if high else (L, U)
    require(r * c * L > 1 if high else R * C * U < 1, "branch monotonicity")
    require(small * exp_bound(-r * c * small, True) < lo, "lower endpoint image")
    require(large * exp_bound(-R * C * large) > hi, "upper endpoint image")
    return L, U


def entropy(p):
    I = Q(".88"), Q("1.12")
    images = {"": (I, I, I)}
    require(len(set(WORDS)) == len(WORDS) and len(WORDS) == 12, "distinct words")
    for word in WORDS:
        require(set(word) <= set("01") and not any(word.startswith(v) for v in WORDS
                if v != word), "prefix code")
        for i in range(len(word)):
            key = word[:i+1]
            if key not in images:
                xyz = images[word[:i]]
                images[key] = (*xyz[1:], branch(p, *xyz, word[i] == "1"))
        require(all(I[0] <= l < u <= I[1] for l, u in images[word]), "return " + word)
    rate = Q(".17")
    require(sum(exp_bound(-rate * len(w)) for w in WORDS) > 1, "entropy bound")
    return len(images) - 1


def mag(pair):
    return max(map(abs, pair))


def angular(case, tokens):
    n = Q(tokens[0])
    _, alpha, beta, _, _, _, A, d, e, f, _ = map(box, tokens)
    require(n in (4, 7, 8) and mag(alpha) < Q("1.3") and mag(beta) < Q(".58")
            and mag(A) < Q("1.03") and d[0] > Q(".17")
            and mag(e) < 1 and mag(f) < Q("1.65"), "angular coefficients")
    values = [a - b * j / k for a in alpha for b in beta for j in e for k in d]
    if case == 28756:
        require(max(values) < Q("-.22"), "axial sink")
    else:
        require(min(values) > Q(".029"), "axial escape")
    print(f"{case}: axial real part in ({floor(1000 * min(values))/1000:.3f}, "
          f"{ceil(1000 * max(values))/1000:.3f})")


def other_cases():
    flows = set()
    for study in ("harmonic", "knots", "links", "knotted-band", "rings", "rotor"):
        for case, data in rows(study):
            flows.add(case)
            if study == "rotor":
                require(sum(mag(box(t))**2 for t in data[1]) <
                        (10 * min(box(t)[0] for t in data[0]))**2 and
                        min(box(t)[0] for t in data[0]) > 0, "precession ball")
            elif len(data[0]) == 9:
                d, a, b, c, *_ = map(box, data[0])
                require(mag(a) + mag(b) + mag(c) < 50 * d[0], "harmonic cube")
            else:
                angular(case, data[0])
    require(flows == {132, 306, 967, 2160, 2479, 21253, 20897, 28756,
                      180844, 26471, 52506, 51256}, "flow cases")
    for study in ("fan", "optical-basins"):
        text = EQUATIONS["forms-20261122-" + study]["parameters"]
        tokens = re.search(r"= \(([^)]+)\)", text)[1].split(", ")
        pump, a, _, _, g, h = map(box, tokens)
        require(0 < a[0] < a[1] < 1 and 0 < h[0] < h[1] < 1
                and mag(g) < 20 and mag(pump) < 64 * (1 - a[1]), "optical cylinder")
    lines = EQUATIONS["anderson"]["exact"].splitlines()
    histories = json.loads("\n".join(lines[1:-1]), parse_float=str)
    for name in ("Case 54", "Case 449"):
        m = histories[name]
        k, c, reg = (box(m[key]) for key in ("k", "c", "regularization_lambda"))
        require(0 < k[0] < k[1] < 4 and k[1] + mag(c) < 6
                and reg[0] > Q(".02")**2, "Anderson bounds")
        sign = 1 if name == "Case 54" else -1
        offset = min(sign * v for v in c)
        require(offset + k[0] * Q(".99") > 3, "root beyond 3")
        # Enclose the sole positive maximum of k tanh(t) - t.
        left = Q("1.26" if name == "Case 54" else "1.05")
        right = left + Q(".01")
        e_left = exp_bound(2 * left, True)
        e_right = exp_bound(2 * right)
        require(k[0] * 4 * e_left > (1 + e_left)**2
                and k[1] * 4 * e_right < (1 + e_right)**2, "critical point")
        e_upper = exp_bound(2 * right, True)
        require(offset > k[1] * (e_upper - 1) / (e_upper + 1) - left, "unique root")
    require(exp_bound(6) > 400, "tail estimate")
    print("Harmonic, precession, optical and Anderson bounds verified")


def main():
    other_cases()
    rec = {case: recruits(data[0]) for case, data in rows("recruits")}
    require(set(rec) == {1008712, 1025516}, "recruitment cases")
    for p in rec.values():
        trap(p)
    shell(rec[1008712])
    edges = entropy(rec[1025516])
    print("1008712: punctured trap verified")
    print(f"1025516: {len(WORDS)} words, {edges} inverse boxes, entropy > 0.17")


if __name__ == "__main__":
    main()
