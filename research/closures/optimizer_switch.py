"""Finite checks for the 2-adic inductions in docs/optimizer-closures.md."""
from fractions import Fraction as Q
import json
from pathlib import Path
import re

from flint import arb as A, ctx

ROOT = Path(__file__).resolve().parents[2]
EQUATIONS = json.loads((ROOT / "records/portrait-equations.json").read_text())["equations"]
ctx.prec = 256


def require(condition):
    if not condition:
        raise ValueError("valuation certificate failed")


def get(case, field):
    for name in ("yogi", "yogi-arc", "yogi-expansion"):
        match = re.search(r"Case " + str(case) + r" .\(([^)]+)\)", EQUATIONS[name][field])
        if match:
            return tuple(map(float, match[1].split(",")))
    raise ValueError(case)


def val(value):
    fraction = Q(value)
    p, q = abs(fraction.numerator), fraction.denominator
    require(p != 0)
    return (p & -p).bit_length() - (q & -q).bit_length()


def prefix(case):
    values = get(case, "parameters") + get(case, "exact")
    b, c, e, x, m, v = map(A, values)
    signs = ""
    for _ in range(4 if case == 44 else 2):
        require(v > x*x or v < x*x)
        s = 1 if v > x*x else -1
        signs += "+" if s == 1 else "-"
        m = b*m + (1-b)*x
        v -= (1-c)*s*x*x
        x -= m/(v.sqrt()+e)
    print(case, signs, tuple(map(val, values)))
    return values, signs


def check(case):
    values, signs = prefix(case)
    B, C, E, X, M, V = map(val, values)
    require(B < 0 and C < 0 and M != X and V > C+2*X)
    M1, V1 = B+min(X, M), C+2*X
    require(E > Q(V1, 2) and M1 < X)
    delta = M1 - Q(V1, 2)
    require(delta > X+1)
    M2 = M1+B
    V2 = V1+1 if signs[0] == signs[1] else C+1+X+delta
    require(V2 < V and E != V2/2)
    X2 = M2-min(E, Q(V2, 2))
    require(X2 < X)
    print("  step 2", X2, M2, V2)
    if case == 44:
        require(signs == "+-++" and (X2, M2, V2) == (Q(-193, 2), -164, -135))
        require((B, C, E, X, M, V) == (-55, -54, -55, -54, -53, -54))
        return
    if case in (4214, 670):
        b, c, e, x, m, v = map(Q, values)
        require(signs[0] == signs[1] and delta-X >= 26 and V-V2 >= 100 and X-M1 >= 53)
        W = 2*(1-c)*x*x/(b*(b*m+(1-b)*x))
        unit = (1-c)/(b*W) if case == 4214 else W
        require(val(1-unit**2) == (9 if case == 4214 else 3))
    x, m, v = map(Q, (X2, M2, V2))
    old = X
    for i in (2, 3, 4):
        require((v == 2*x) == ((case, i) in ((4214, 3), (670, 2), (670, 4))))
        require(x > m and v > C+2*x and E > (C+2*x)/2)
        if case in (4214, 670):
            require(E-v/2 >= 14 and old-x >= 24 and x-m >= 80 and v-(C+2*x) >= 49)
        v = C+2*x
        m += B
        old, x = x, m-v/2
        require(x < old)
        if i == 2:
            X3, M3, V3 = x, m, v
            print("  step 3", x, m, v)
        if i == 3:
            require((x, m) == (X2+B, M2+2*B))
            print("  step 4", x, m, v)
    require((x, m, v) == (X3+B, M3+2*B, V3+2*B))
    if case in (4214, 670):
        require(old-x >= 24)


if __name__ == "__main__":
    for number in (44, 7590, 4214, 125, 670):
        check(number)
