"""Case 39 peak barriers and certified inlets. Companion to optimizer_peak.cpp."""
import json
from pathlib import Path

from flint import arb as A, ctx
import numpy as np
from scipy.stats import qmc

ROOT = Path(__file__).resolve().parents[2] / "results/yogi-tanh"
ctx.prec = 128


def require(condition):
    if not condition:
        raise ValueError("unresolved peak estimate")


def band(l, h):
    return A(l).union(A(h))


def record(folder):
    archive = json.loads((ROOT / folder / "analysis.json").read_text())["runs"]
    return next(row for row in archive if row["id"] == 39)


box = [band(l, h) for l, h in [(".98912460", ".98912468"), (".4454789", ".4454790"),
                              (".00006933", ".00006938"), ("2446.62", "2446.64")]]
b, c, e, k = box
a, g = 1-b, 1-c
speed = A("1.00000001")
generic = ((".545", ".0", ".30", ".65", "1.05", "1.56"),
           ("4.50", "4.40", "4.28", "3.80", "2.40"), "4.56")
small = ((".47", ".0", ".60", "1.30", "1.56"),
         ("3.20", "3.15", "2.96", "2.40"), "3.24")


def descent(special):
    slopes, intercepts, crossing = small if special else generic
    loss, *A0 = map(A, slopes)
    B0 = list(map(A, intercepts))
    threshold = A(crossing)
    pairs = list(zip(A0, B0, strict=True))
    b0 = A(".989")
    factor = A(".01087")/A(".00245").sqrt() if special else A(0)

    def excess(s, u, v):
        return (u-loss)*s**2+v*(1-factor*s)/b0

    # Check the crossing and the activation floor for large ratios.
    require(g*(k*A(".355")*B0[0]*A(".00079")).tanh() > loss)
    require(threshold > A("1.555")*speed**2/threshold)
    for u, v in pairs:
        require(v/b0 < threshold)
        if u > loss:
            require(excess(speed/threshold.sqrt(), u, v) < threshold)
    # Large output y >= 8. The quadratic lower bound dominates the translation.
    require(A(".005")*64+A("2.4") >
            A("1.555")*(2*speed/A("1.56").sqrt()+speed**2/(A("1.56")*64)))
    require((loss-A(".005"))*64 > B0[0]/b0)

    # In each cell, P is a certified lower endpoint for max(u*y^2+v).
    n = 4096
    for i in range(8*n):
        y = band(i, i+1)/n
        P = max((u*y**2+v).lower() for u, v in pairs)
        h = y+speed/P.sqrt()
        require(P > A("1.555")*h**2)
        for u, v in pairs:
            if u > loss:
                require(P > excess(y, u, v) and P > excess(h, u, v))
            else:
                r = y+1/((v/b0).sqrt()+A(".005"))
                require(P > excess(r, u, v))
    print("Small" if special else "General", "descent envelope checked")


def scalar_bounds():
    require(a > A(".01087") and b > A(".989"))
    require(A(".667")**2 < c and A(".667")**2 < g*(k*A(".0005")).tanh())
    require(1+g < A("1.555") and 1-1/A("1.555") > A(".355"))
    P, d = A(".073"), A(".667")
    u = P-speed*a/d
    require(u > A(".05669") and u**2 > A(".0005"))
    require(u-2*speed*a*P/(d*u) > A(".0147"))
    require(a*P > A(".00079") and b-speed*a/(d*u) > 0)
    require((b-speed*a/(d*u))*a*P+a*u > A(".00117"))
    require(g*(k*A(".555")*P**2).tanh() > A(".005"))
    require(e/A(".00079").sqrt() < A(".005"))
    for t, lower in ((".00117", ".00115"), (".0024", ".00235")):
        T = A(t)
        require(b*T > A(lower) and b*T/((A("4.5")*T).sqrt()+e) > T)
        require(A("1.56")*T+A("4.4") < A("4.5"))
    # After an x crossing, W >= .03 suffices for eight positive velocity steps
    # if one assumes the next peak is smaller than C*sqrt(W).
    s, C = A(".03").sqrt(), (A("4.56")/A("1.56")).sqrt()
    terms = [b**i*(s+C)-C for i in range(1, 9)]
    require(terms[-1] > 0 and sum(terms) > (A("4.56").sqrt()*s+e)*C)
    require(C*s > A(".039") and 2*A(".00115").sqrt() > A(".039"))
    require(4*A("1.56") > A("4.56"))
    # Uniform boundedness, including asymptotically autonomous tails.
    require(b**256 < A(".125"))
    require(min((e*k.sqrt()).lower(), c.sqrt().lower(), A(".5").sqrt().lower(),
                (g*A(".5").tanh()).sqrt().lower())*300 > speed)
    require(speed/c.sqrt() < A("1.51") and A("1.51")*300*A("2.51") < 1200 and 300*a < 4)
    require(256*((1200*A("1e10")).sqrt()+4) < A("1e10")/4)
    require(c < b and 1/(1-b**1800) < speed)


def inlet(initial, parameters, bias, deadline):
    x, m, v = initial
    p, q, d, r = parameters
    bp = cp = A(1)
    for t in range(deadline+1):
        M = p*m+(1-p)*x
        if t >= (1800 if bias else 0):
            if (m > 0 > M and x < 0) or (m < 0 < M and x > 0):
                if A(".039") < abs(x) < A("1e10") and 0 < v < A("1.56")*x**2:
                    return t
        v -= (1-q)*(r*(v-x*x)).tanh()*x*x
        require(v > 0)
        if bias:
            bp *= p
            cp *= q
        multiplier = (1-cp).sqrt()/(1-bp) if bias else 1
        x -= multiplier*M/(v.sqrt()+d)
        m = M
    raise ValueError("no inlet")


def check_starts():
    portrait, upstream = record("render"), record("upstream")
    for parameters in (portrait["parameters"], upstream["parameters"]):
        for p, value in zip(box, parameters, strict=True):
            require(p.contains(A(value)) and p.contains(A(str(value))))
    point = [band(t, str(t)) for t in portrait["start"]]
    require(inlet(point, box, False, 7) == 7)
    print("Portrait inlet at step 7 across the parameter box")
    ctx.prec = 2400
    effective = list(map(A, upstream["parameters"]))
    scout = list(map(A, portrait["parameters"]))
    starts = list(map(A, upstream["initial"]))
    print("Library inlet", inlet(starts, effective, True, 1850))
    print("Ideal normalized inlet", inlet([A(.73), A(0), A("1e-5")/scout[3]], scout, True, 1850))
    protocol = json.loads((ROOT / "cohorts/protocol.json").read_text())
    for bias in (False, True):
        v = A(1e-5/portrait["parameters"][3]) if bias else A(0)
        entries = [inlet((A(x), A(0), v), scout, bias, 1850 if bias else 400)
                   for x in protocol["amplitudes"]]
        require(len(entries) == 22)
        print("22 cold starts, bias", bias, "latest verified inlet", max(entries))
    sample = protocol["boxes"][0]
    require(sample["id"] == 39)
    low, high = map(np.array, (sample["lower"], sample["upper"]))
    volume = qmc.Sobol(3, scramble=True, seed=2026110164).random_base2(6)
    points = low+volume*(high-low)
    require(points[4].tolist() == [-.07626075222423878, -.0012163315173178493, .2787112573171904])
    entries = [inlet(list(map(A, xyz)), scout, False, 400)
               for i, xyz in enumerate(points.tolist()) if i != 4]
    print("63 state-box starts, latest verified inlet", max(entries))


if __name__ == "__main__":
    scalar_bounds()
    descent(False)
    descent(True)
    check_starts()
