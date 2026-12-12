"""Finite-site RAAR. Validate orbit tubes, symbolic returns and access from the start cell.

Run with Python and python-flint 0.9.0. All model inputs and trial radii
are exact dyadics. See docs/frontier-sites.md for the implication.
"""
from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from math import gcd, isfinite
from pathlib import Path

from flint import arb as A
from flint import ctx


ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "results/raar-constellations/runs/raar-constellation-long01/report.json"

# a -> ... -> w - 1 -> a. An extra edge v - 1 -> h permits another loop.
# At h = a the extra edge is a shortcut. Otherwise it repeats an inner loop.
RETURNS = {
    124: (6543, 6543, 8147, 13850),
    611: (4237, 5672, 6289, 6441),
    896: (12534, 16140, 17200, 17770),
    1504: (3680, 3680, 3784, 3917),
    1725: (2346, 2346, 2985, 3140),
    1873: (7465, 8283, 9415, 10050),
}


# Prefix length, shortest period on its latter half, entropy in billionths,
# transverse dimension in millionths and vertical dimension in millionths.
# Final entry bounds the excess of the basin dimension over two, in millionths.
CLAIMS = {
    124: (7613, 3710, 185653, 7015, 12386, 7295),
    611: (4819, 2410, 558988, 8833, 9214, 9862),
    896: (5411, 2703, 267283, 6146, 17523, 6519),
    1504: (1689, 830, 4302208, 27597, 61892, 28743),
    1725: (2236, 1118, 971358, 12203, 32619, 12441),
    1873: (5916, 2855, 394795, 12211, 2894, 12598),
}


def require(condition, info):
    if not condition:
        raise ArithmeticError(info)


def lift(x):
    """Use the exact dyadic value of a binary64 input."""
    n, d = x.as_integer_ratio()
    result = A(n) / d
    require(result.is_exact(), "inexact lift")
    return result


def squared(p, q):
    return sum((x-y)*(x-y) for x, y in zip(p, q))


@dataclass
class Edge:
    target: int
    # Absolute values of centered derivative entries and map defects.
    a: A
    b: A
    c: A
    d: A
    x: A
    y: A
    z: A
    r: A
    source_norm: A
    target_norm: A


def frames(initial, beta, sites, indices):
    """Construct dyadic centers and frames. No requirement of exact recurrence."""
    a, h, v, w = indices
    require(0 < a <= h < v < w, indices)
    centers = [initial]
    axes = [(A(1), A(0))]
    labels, graph = [], []
    for i in range(w):
        p = centers[i]
        # The choice is only a guess until the full box is checked.
        site = min(range(len(sites)), key=lambda j: float(squared(p, sites[j])))
        labels.append(site)
        s = sites[site]
        x, y = 2*s[0]-p[0], 2*s[1]-p[1]
        r = (x*x+y*y).sqrt()
        require(r > 0, ("axis at center", i))
        u, t = x/r, y/r
        image = tuple(beta*(l+m)+(1-2*beta)*n for l, m, n in zip(p, (u, t, 0), s))
        aa, ab, dd = beta*(1-t*t/r), beta*u*t/r, beta*(1-u*u/r)
        f, g = axes[i]
        ax, ay = aa*f+ab*g, ab*f+dd*g
        bx, by = -aa*g+ab*f, -ab*g+dd*f
        length = (ax*ax+ay*ay).sqrt()
        require(length > 0, ("frame", i))
        if i+1 < w:
            centers.append(tuple(k.mid() for k in image))
            axes.append(((ax/length).mid(), (ay/length).mid()))

        row = []
        targets = [i+1] if i+1 < w else [a]
        if i+1 == v:
            targets.append(h)
        for j in targets:
            l, m = axes[j]
            n2 = l*l+m*m
            require(n2 > 0, ("frame determinant", j))
            dx, dy, dz = (k-q for k, q in zip(image, centers[j]))
            row.append(Edge(
                j, abs((l*ax+m*ay)/n2), abs((l*bx+m*by)/n2),
                abs((l*ay-m*ax)/n2), abs((l*by-m*bx)/n2),
                abs((l*dx+m*dy)/n2), abs((l*dy-m*dx)/n2), abs(dz),
                r, (f*f+g*g).sqrt(), n2.sqrt(),
            ))
        graph.append(row)
    return centers, labels, graph


def trial_radii(graph, beta):
    """Untrusted binary64 iteration. The verifier below accepts only strict inequalities."""
    tiny = 2.0**-395
    inflate = 1.0003
    rows = [[(e.target, *map(float, (e.a, e.b, e.c, e.d, e.x, e.y, e.z, e.r)))
             for e in row] for row in graph]
    n = len(rows)
    A0, B, Z = [[tiny]*n for _ in range(3)]
    for _ in range(120):
        changed = False
        for i in reversed(range(n)):
            m = A0[i]+B[i]
            for j, a, b, _, _, x, _, _, r in rows[i]:
                err = 2*m*m/((r-m)*(r-m))
                u = inflate*(x+A0[j]+b*B[i]+err)/a+tiny
                changed |= u > A0[i]*1.00001
                A0[i] = max(A0[i], u)
        for i, row in enumerate(rows):
            m = A0[i]+B[i]
            for j, _, _, c, d, _, y, z, r in row:
                err = 2*m*m/((r-m)*(r-m))
                v = inflate*(y+c*A0[i]+d*B[i]+err)+tiny
                t = inflate*(z+beta*Z[i])+tiny
                changed |= v > B[j]*1.00001 or t > Z[j]*1.00001
                B[j], Z[j] = max(B[j], v), max(Z[j], t)
        if not changed:
            break
    return list(zip(A0, B, Z))


def verify_tubes(graph, centers, labels, sites, beta, radii):
    require(len(graph) == len(radii) == len(centers) == len(labels), "graph size")
    require(all(t > 0 and isfinite(t) for row in radii for t in row), "invalid radii")
    bounds = [tuple(map(lift, row)) for row in radii]
    require(bounds[0][0] < A(2)**-265, ("initial radius", bounds[0][0]))
    require(bounds[0][1] == bounds[0][2] == A(2)**-395, "stable disk")
    factor = A(9999)/10000
    for i, row in enumerate(graph):
        p, site = centers[i], labels[i]
        s = sites[site]
        x, y, z = bounds[i]
        radius = row[0].source_norm*(x+y)
        for j, q in enumerate(sites):
            if j != site:
                gap = squared(p, q)-squared(p, s)
                slack = A(2)**-64
                variation = 2*(squared(s[:2], q[:2]).sqrt()*(radius+slack)
                               + abs(s[2]-q[2])*(z+slack))
                require(gap > variation, ("nearest", i, j))
        for e in row:
            t = e.target
            X, Y, Z = bounds[t]
            require(e.r > radius, ("axis", i))
            require(abs(e.r-1) > radius, ("critical", i))
            err = 2*beta*radius*radius/((e.r-radius)*(e.r-radius)*e.target_norm)
            require(e.x+X+e.b*y+err < factor*e.a*x, ("backward", i, t))
            require(e.y+e.c*x+e.d*y+err < factor*Y, ("forward", i, t))
            require(e.z+beta*z < factor*Z, ("vertical", i, t))
    return bounds


def prefix(graph, beta, steps):
    """Enclose the true archived orbit and its transported first basis vector."""
    upper = A.upper
    x = y = z = A(2)**-440
    lower_x = upper_x = A(1)
    upper_y = A(0)
    for i, row in enumerate(graph[:steps]):
        e = row[0]
        require(e.target == i+1, ("prefix", i))
        m = x+y
        radius = e.source_norm*m
        require(radius < A(2)**-64 and z < A(2)**-64 and e.r > radius,
                ("prefix box", i, radius))
        delta = 2*beta*radius*e.source_norm/((e.r-radius)*(e.r-radius)*e.target_norm)
        err = delta*m
        x, y, z = (upper(e.x+e.a*x+e.b*y+err),
                   upper(e.y+e.c*x+e.d*y+err), upper(e.z+beta*z))
        error = delta*(upper_x+upper_y)
        lower_x, upper_x, upper_y = ((e.a*lower_x-e.b*upper_y-error).lower(),
                                    upper(e.a*upper_x+e.b*upper_y+error),
                                    upper(e.c*upper_x+e.d*upper_y+error))
        require(lower_x > 0, ("derivative", i))
    require(lower_x*e.target_norm > A(2)**300, "derivative growth")


def loop_bound(edges, beta, bounds):
    x = y = lower = A(1)
    r0, s0, _ = bounds[edges[0][0]]
    slope = (s0/r0).upper()
    for i, edge in edges:
        r, s, _ = bounds[i]
        m = edge.source_norm*(r+s)
        d = 2*beta*m*edge.source_norm/((edge.r-m)*(edge.r-m)*edge.target_norm)
        growth = (edge.a*r-edge.b*s-d*(r+s))/bounds[edge.target][0]
        require(growth > 1, ("cone", i))
        local = edge.a-d-(edge.b+d)*slope
        require(local > 0, ("slope", i))
        ratio = (edge.c+d+(edge.d+d)*slope)/local
        j = edge.target
        slope = min(ratio.upper(), (bounds[j][1]/bounds[j][0]).upper())
        lower = (lower*local).lower()
        x, y = ((edge.a*x+edge.b*y+d*(x+y)).upper(),
                (edge.c*x+edge.d*y+d*(x+y)).upper())
    bits = 1
    while not (x < A(2)**bits and y < A(2)**bits):
        bits += 1
        require(bits < 5000, "oversized loop bound")
    floor = 0
    while lower > A(2)**(floor+1):
        floor += 1
    require(floor > 1, "weak cone")
    return floor, bits


def block_check(labels, indices, beta, sites, graph, bounds):
    a, h, v, w = indices
    inner, outer = labels[h:v], labels[v:w]+labels[a:v]
    p, q = len(inner), len(outer)
    require(p < q, "loop ordering")
    small, large = bytes(inner), bytes(outer)
    require((small+small).find(small, 1) == p, "imprimitive inner loop")
    require(small != large[:p], "indistinguishable futures")
    for left in (small, large):
        for right in (small, large):
            require((left+right[:p-1]).find(large[:p], 1) == -1, "marker")
    require(beta**p+beta**q < 1, "overlapping vertical histories")
    # Reduce the dyadic translations modulo an odd integer. Inequality
    # of residues proves inequality in Q even for very long blocks.
    modulus = 1000000007

    def residue(t):
        m, e = t.man_exp()
        return int(m)*pow(2, int(e), modulus) % modulus

    b = residue(beta)
    heights = [residue(x[2]) for x in sites]

    def translation(word):
        z = 0
        for site in word[-1:]+word[:-1]:
            z = (b*z+(1-2*b)*heights[site]) % modulus
        return z

    require((translation(inner)*(1-pow(b, q, modulus))
             - translation(outer)*(1-pow(b, p, modulus))) % modulus != 0,
            "equal vertical fixed points")
    first = [(v-1, graph[v-1][1])]+[(i, graph[i][0]) for i in range(h, v-1)]
    second = [(i, graph[i][0]) for i in range(v-1, w)]+[(i, graph[i][0]) for i in range(a, v-1)]
    return p, q, loop_bound(first, beta, bounds), loop_bound(second, beta, bounds)


def check(run, initial):
    case = run["id"]
    indices = RETURNS[case]
    beta = lift(float.fromhex(run["beta_hex"]))
    sites = [tuple(lift(float.fromhex(t)) for t in s) for s in run["point_hex"]]
    require(0 < beta < 1 and all(len(s) == 3 for s in sites), "model")
    centers, labels, graph = frames(initial, beta, sites, indices)
    radii = trial_radii(graph, float(beta))
    bounds = verify_tubes(graph, centers, labels, sites, beta, radii)
    steps, period, entropy, transverse, vertical, ceiling = CLAIMS[case]
    require(0 < steps < indices[2], "prefix length")
    prefix(graph, beta, steps)
    tail = bytes(labels[steps//2:steps])
    shortest = next(i for i in range(1, len(tail)+1) if tail[:-i] == tail[i:])
    require(period == shortest, ("shortest finite period", shortest))
    p, q, m, n = block_check(labels, indices, beta, sites, graph, bounds)

    def above(a, b, t):
        require((-a*t).exp()+(-b*t).exp() > 1, ("exponent", a, b, t))

    above(p, q, A(entropy)/10**9)
    above(m[1], n[1], A(transverse)*A(2).log()/10**6)
    above(p, q, -A(vertical)*beta.log()/10**6)
    power = A(ceiling)*A(2).log()/10**6
    require((-m[0]*power).exp()+(-n[0]*power).exp() < 1, "basin dimension")
    d = gcd(p, q)
    print(f"Case {case}: loops {p}, {q}, all multiples of {d} from {p*q//d+d}, "
          f"growth bits {m}, {n}, initial radius {radii[0][0]:.5e}, "
          f"prefix {steps}, suffix period {period}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=int, nargs="*")
    cases = parser.parse_args().cases or list(RETURNS)
    ctx.prec = 512
    data = json.loads(REPORT.read_text())
    initial = tuple(map(lift, data["initial"]))
    require(initial == tuple(map(lift, (0.317, -0.211, 0.419))), "start")
    for number in cases:
        check(next(run for run in data["cases"] if run["id"] == number), initial)
