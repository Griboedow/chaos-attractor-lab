"""A separate Adamax Case 4099 attractor and an exhaustive replay of the finite cohort."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import arb as A, ctx
import numpy as np
from scipy.stats import qmc

from optimizer_sheets import column, expanding, polygon, require

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/closures"))
from optimizer_adamax import check_basin, prove_cycles  # noqa: E402

DATA = ROOT / "results/adamax-geometry"
INPUT_SHA = "e166764f9e661852808f707ebce534665d59a1f285f5efa938f3a30dde2d6d71"
LEVELS = (85894, 85223, 84846, 84479, 83810, 83037, 82262, 81265, 80087, 78663,
          78498, 78797, 82038, 86608, 90374, 89034, 88812, 88129, 87364, 86579, 85894)
EXTRA = {10534: 8275, 12071: -4375, 18823: -4308}


def boundary(r):
    # Evaluate each possibly touched affine piece on the whole interval.
    # The midpoint only picks a starting segment for the two outward scans.
    t = 20*r
    j = max(0, min(19, int(float(t))))

    def line(i):
        return (LEVELS[i]+(t-i)*(LEVELS[i+1]-LEVELS[i]))/100000

    value = line(j)
    i = j
    while i > 0 and not t > i:
        i -= 1
        value = value.union(line(i))
    i = j+1
    while i < 20 and not t < i:
        value = value.union(line(i))
        i += 1
    return value


def verify_return(parameters):
    b, c, e = parameters
    a = 1-b
    speed = A("1.000000005", "5e-9")
    require(min(LEVELS) > 78000 and max(LEVELS) < 91000 and LEVELS[0] == LEVELS[-1])
    require(c*A("1.5") < 1 and A(".78")/2 > e)
    require(1/(1-b**181) < A("1.00000001"))

    def check(P, r):
        if P < boundary(r):
            return True
        # The first denominator resets, and the first momentum has a fixed sign.
        m = -a*(1-r)*P
        u = P+e
        x = -P-speed*m/u
        for _ in range(1, 14):
            M = b*m+a*x
            if not M < 0:
                if not (x > A(".78") and x < 3 and u < A("1.5")*x):
                    return False
                if not x > A(".91") and not x > boundary(-b*m/(a*x)):
                    return False
                if M > 0:
                    return True
                # Continue only the part still moving to the right.
                M = M.min(A(0))
            u = (abs(x)+e).max(c*u)
            if not u > 0:
                return False
            m = M
            x -= speed*M/u
        return False

    work = [(A("1.875", "1.125"), A(".5", ".5"), 0)]
    count = 0
    while work:
        P, r, depth = work.pop()
        count += 1
        if check(P, r):
            continue
        require(depth < 36)
        if P.rad() > r.rad()*A(".3"):
            d = P.rad()/2
            for sign in (-1, 1):
                work.append((P.mid()+A(sign*d, d), r, depth+1))
        else:
            d = r.rad()/2
            for sign in (-1, 1):
                work.append((P, r.mid()+A(sign*d, d), depth+1))
    print("Return through step 13 certified on", count, "boxes including subdivisions", flush=True)


def polygon_to_section(parameters):
    b, c, e = parameters
    a = 1-b
    Z, B, D, H = polygon()
    require([list(D.tolist()[i]) for i in [0, 6, 12, 18]]
            == [[1000, 0], [0, 1000], [-1000, 0], [0, -1000]])
    t = column(A("-.025", ".093"), A("-.063", ".117"))
    for j in range(2):
        require(t[j, 0].contains((-H[12+6*j, 0]/1000).union(H[6*j, 0]/1000)))
    x, m = Z+B*t
    u = A(0)
    for _ in range(2):
        m = b*m+a*x
        u = (abs(x)+e).max(c*u)
        x -= m/u
    require(-x > A("1.94") and -x < A("2.22"))
    require(m > 0 and b*m+a*x < 0 and u < A("1.5")*(-x))


def entry(point, parameters, limit, biased=False):
    b, c, e = parameters
    a = 1-b
    x, m, u = point
    power = A(1)
    for i in range(limit+1):
        M = b*m+a*x
        if ((not biased or i >= 180) and x*m < 0 and M*x > 0
                and abs(x) > A(".78") and abs(x) < 3 and u < A("1.5")*abs(x)
                and abs(x) > boundary(-b*m/(a*x))):
            return i
        reset, keep = abs(x)+e, c*u
        if reset > keep:
            u = reset
        elif reset < keep:
            u = keep
        else:
            return None
        if biased:
            power *= b
            x -= M/(u*(1-power))
        else:
            x -= M/u
        m = M
    return None


def signed_starts(parameters):
    protocol = json.loads((DATA / "cohorts/protocol.json").read_text())
    amplitudes = protocol["cold_amplitudes"]
    require(len(amplitudes) == 22)
    for biased in (False, True):
        times = [entry((A(x), A(0), A(0)), parameters, 240, biased) for x in amplitudes]
        require(None not in times)
        print("22 signed starts, bias", biased, "by step", max(times), flush=True)
    lib = json.loads((DATA / "upstream-long/protocol.json").read_text())
    alpha = A(lib["alpha"])
    x, e = A(lib["initial_theta"])/alpha, A(lib["epsilon"])/alpha
    require(abs(e-A("5e-6")) < A("1e-8"))
    time = entry((x, A(0), A(0)), [*parameters[:2], e], 240, True)
    require(time is not None)
    print("Normalized library start with bias at step", time, flush=True)


def cohort(parameters):
    protocol = json.loads((DATA / "approach/protocol.json").read_text())
    lo, hi = np.array(protocol["box_bounds"][1])
    points = qmc.Sobol(3, scramble=True, seed=protocol["seed"]).random_base2(15)
    coordinates = lo+points*(hi-lo)
    require(sha256(coordinates.astype("<f8").tobytes()).hexdigest() == INPUT_SHA)
    entries = json.loads((ROOT / "records/optimizer-adamax-entries.json").read_text())
    old = {int(i): t for i, t in entries.items() if t}
    exceptions = {int(i) for i, t in entries.items() if not t}
    require(exceptions == {8399, 18753, 28465, 29966})
    require(len(old) == 432 and set(map(int, entries)).isdisjoint(EXTRA))
    captures = old | EXTRA
    times = {}
    for i, point in enumerate(coordinates):
        if i in captures:
            continue
        for precision, limit in [(180, 130), (1000, 750)]:
            with ctx.workprec(precision):
                time = entry(list(map(A, point.tolist())), parameters, limit)
            if time is not None:
                break
        require(time is not None)
        times[i] = time
    require(len(times) == 32333 and max(times.values()) <= 688)
    print("Wing entries", len(times), "by step", max(times.values()), flush=True)
    print("Former exceptions", {i: times[i] for i in sorted(exceptions)}, flush=True)

    packet = np.load(DATA / "outlier-analysis/cycle.npz")
    Z, C, phases = prove_cycles(parameters, packet["orbit"])
    require(all(abs(p[0, 0]) < A(".716") for p in phases))
    for i, steps in captures.items():
        check_basin(i, coordinates[i], steps, Z, C, phases, parameters)
    direct = sum(t > 0 for t in captures.values())
    require(direct == 219 and len(captures)-direct == 216)
    print("Verified original and reflected cycle basins", direct, len(captures)-direct)


def main():
    ctx.prec = 104
    family = [A(t, "1e-8") for t in (".9", ".5", "5e-6")]
    verify_return(family)
    polygon_to_section(family)
    expanding(family)
    ctx.prec = 900
    archive = json.loads((DATA / "render/analysis.json").read_text())["runs"][1]
    require(archive["id"] == 4099 and archive["parameters"] == [.9, .5, 5e-6])
    point = tuple(A(t)+A(0, A("1e-5")) for t in archive["start"])
    require(entry(point, family, 0) == 0)
    parameters = list(map(A, archive["parameters"]))
    signed_starts(parameters)
    cohort(parameters)


if __name__ == "__main__":
    main()
