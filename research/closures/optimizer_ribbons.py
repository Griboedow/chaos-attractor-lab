"""Interval trap and two crossing times for smooth Yogi Case 2850."""
from collections import deque
from functools import lru_cache
import json
from pathlib import Path

from flint import arb as A, arb_mat as Matrix, ctx

ROOT = Path(__file__).resolve().parents[2]
ctx.prec = 100
RECORD = json.loads((ROOT / "results/yogi-tanh/render/analysis.json").read_text())["runs"][0]
if RECORD["id"] != 2850:
    raise ValueError("unexpected record")
b, c, e, k = (A(str(t), A("1e-6")) for t in RECORD["parameters"])
a, g = 1-b, 1-c


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def hull(x, y):
    return A(x).union(A(y))


def column(*entries):
    return Matrix([[s] for s in entries])


def cells(value, resolution):
    scaled = value*resolution
    first = int(scaled.lower().floor().unique_fmpz())
    last = int(scaled.upper().floor().unique_fmpz())
    return range(first, last+1)


def activation(value):
    return hull(value.lower().tanh(), value.upper().tanh())


def flip(state):
    x, m, v = state
    M = b*m + a*x
    P = x*x
    V = v - g*activation(k*(v-P))*P
    require(V > 0, "positive denominator")
    return column(M/(V.sqrt()+e)-x, -M, V)


PL, PH = A(".83"), A(".98")
X1, X2 = A(".419"), A(".481")
V1, V2 = A(".179"), A(".224")


def trap():
    n = 900
    pad = A(0, A("1e-8"))

    @lru_cache(None)
    def cell(i):
        return hull(i, i+1)/n

    @lru_cache(None)
    def row(j):
        v = cell(j)/2
        d = v.sqrt()+e
        require(d < PL, "invalid ratio chart")
        # p*d/(p-d) decreases with p and increases with d.
        r = hull(PH*d.lower()/(PH-d.lower()), PL*d.upper()/(PL-d.upper()))
        p = a-b*r
        require(PL < p < PH, "ratio chart exit")
        return v, p

    seen = {(i, j) for i in cells(hull(X1, X2), n) for j in cells(hull(V1, V2), 2*n)}
    pending = deque(sorted(seen))
    while pending:
        i, j = pending.popleft()
        require(80 <= i <= 545 and 168 <= j <= 600, "grid exit")
        v, p = row(j)
        x = cell(i)
        P = x*x
        V = v - g*activation(k*(v-P))*P + pad
        for h in cells(V, 2*n):
            v2, _ = row(h)
            d = V.intersection(v2).sqrt()+e
            X = x*(p/d-1)+pad
            for ii in cells(X, n):
                if (ii, h) not in seen:
                    seen.add((ii, h))
                    pending.append((ii, h))
    count = len(seen)
    stack = [seen.pop()]
    while stack:
        i, j = stack.pop()
        for key in ((i+1, j), (i-1, j), (i, j-1), (i, j+1)):
            if key in seen:
                seen.remove(key)
                stack.append(key)
    require(not seen, "disconnected cell block")
    print("Connected strict trap in reflected coordinates.", count, "cells")


Z = column(".450545", "-.407081", ".202991")
B = Matrix([[1, ".0299", ".6783"], [".2534", 1, 0], ["-.5862", 0, 1]])
C = B.inv()
A1, A2, B1, B2, U = map(A, ("-.005", ".017", "-.0055", ".003", ".026"))


def in_seed(state):
    x, m, v = state
    if not (X1 < x < X2 and V1 < v < V2):
        return False
    previous = -m/(v.sqrt()+e) - x
    return previous > 0 and PL < -m/previous < PH


def jac(x, m, v):
    M = b*m + a*x
    P = x*x
    T = activation(k*(v-P))
    V = v-g*T*P
    if not V > 0:
        return None
    s = V.sqrt()
    d = e+s
    q = k*g*(1-T**2)*P
    dx, dv = 2*x*(q-g*T), 1-q
    j = -M/(2*s*d*d)
    return Matrix([[a/d-1+j*dx, b/d, j*dv], [-a, -b, 0], [dx, 0, dv]])


def propagate(box, steps):
    L = B
    dp = column(*(v-v.mid() for v in box))
    center = Z+B*column(*(v.mid() for v in box))
    for _ in range(steps):
        J = jac(*(center+L*dp))
        if J is None:
            return None
        L = J*L
        center = flip(center)
    return C*(center-Z) + (C*L)*dp


def verify_box(steps, face=0):
    left, right = {0: (-U, U), 1: (A("-.008"), A(".008")),
                   3: (A(".018"), A(".025"))}[steps]
    if face == -1:
        right = left
    if face == 1:
        left = right
    stack = [[(left, right), (A1, A2), (B1, B2)]]
    count = 0
    while stack:
        bounds = stack.pop()
        box = [hull(l, h) for l, h in bounds]
        count += 1
        if steps == 0:
            if in_seed(Z+B*column(*box)):
                continue
        else:
            image = propagate(box, steps)
            if image is not None:
                u, y, z = image
                s = u if steps == 1 else -u
                if ((face == -1 and s > U) or (face == 1 and s < -U) or
                        (face == 0 and (s > U or s < -U or (A1 < y < A2 and B1 < z < B2)))):
                    continue
        # The floating weights only decide which dimension to subdivide.
        weights = (1, .06, .12) if steps else (1, 1, 1)
        widths = [float(h-l)*w for (l, h), w in zip(bounds, weights)]
        require(count <= 200000 and max(widths) > 1e-10, "subdivision failed")
        j = widths.index(max(widths))
        l, h = bounds[j]
        mid = (l+h)/2
        for interval in [(l, mid), (mid, h)]:
            new = bounds.copy()
            new[j] = interval
            stack.append(new)
    print("Checked steps", steps, "face", face, "boxes", count)


def main():
    require(in_seed(column(*(hull(t, str(t)) for t in RECORD["start"]))), "portrait inlet")
    require(in_seed(flip(flip(column(hull(.73, ".73"), 0, hull(0, "1e-6"))))), "cold inlet")
    trap()
    verify_box(0)
    for n in (1, 3):
        for face in (-1, 1, 0):
            verify_box(n, face)
    require(A("1.465").log() > A(".38") and A("1.465")**3 < A("1.465")**2+1, "entropy")


if __name__ == "__main__":
    main()
