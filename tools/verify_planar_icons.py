"""Trapping and symbolic returns for three cyclic polynomials (NumPy, SciPy).

Usage: python tools/verify_planar_icons.py. No sampled orbit is an input.
Enclosures use rational arithmetic. Q is the grid proof denominator.
See docs/attraction-audit.md for the argument and scope.
"""
import json
from dataclasses import dataclass
from math import isqrt
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy import ndimage

Q = 2**24
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'results/wow_search_20261122/symmetry/numerics.json'
# Number of cells per unit length, analytic radius bound, expected trap
# statistics (squares, count of components, image of each in raster order).
SETTINGS = {1723: (512, F(3, 2)), 14725: (2048, F(1)), 11450: (256, F(3, 5))}
EXPECTED = {1723: (270024, 1, [1]), 14725: (1558318, 3, [1, 1, 2]),
            11450: (14453, 5, [1, 4, 1, 3, 2])}


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def ceiling(x):
    return -((-x) // 1)


class Interval:
    """Closed intervals, bounds in units of 1/Q. No floating operations."""

    def __init__(self, lo, hi):
        # The next sum is bounded by 256 Q and each product by (128 Q)^2
        # = 2^62. Complex products are rescaled before adding.
        require(np.min(lo) >= -128 * Q and np.max(hi) <= 128 * Q, 'range')
        self.lo, self.hi = lo, hi

    @classmethod
    def scalar(cls, value):
        return cls(value * Q // 1, ceiling(value * Q))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __mul__(self, other):
        a, b = self.lo * other.lo, self.lo * other.hi
        c, d = self.hi * other.lo, self.hi * other.hi
        lo = np.minimum(np.minimum(a, b), np.minimum(c, d))
        hi = np.maximum(np.maximum(a, b), np.maximum(c, d))
        return Interval(lo // Q, -((-hi) // Q))

    def magnitude(self):
        return np.maximum(-self.lo, self.hi)


class Complex:
    def __init__(self, x, y):
        self.x, self.y = x, y

    def __add__(self, z):
        return Complex(self.x + z.x, self.y + z.y)

    def __mul__(self, z):
        return Complex(self.x * z.x + -(self.y * z.y), self.x * z.y + self.y * z.x)

    def scale(self, a):
        return Complex(a * self.x, a * self.y)

    def conjugate(self):
        return Complex(self.x, -self.y)


def evaluator(params, radius, h, case):
    n, l, a, b, g, w, d, p, q = params
    require(n.denominator == 1 and n in (3, 4, 8), 'invalid degree')
    n = int(n)
    I = Interval.scalar
    L = Complex(I(l), I(w))
    A = Complex(I(a), I(d))
    E = Complex(I(p), I(q))

    # For c z^j bar(z)^k, total degree m, the second directional
    # derivative on |z| <= R has norm at most |c| m(m-1) R^(m-2).
    terms = [(abs(a) + abs(d), 3), (abs(b), n+1),
             (abs(g), n-1), (abs(p) + abs(q), 2*n-1)]
    H = sum(c * m * (m-1) * radius**(m-2) for c, m in terms)
    remainder = ceiling(H * h*h / Q)  # half diagonal squared is 2(h/Q)^2
    require(remainder < Q and 0 < h <= Q // 2, 'cell size')

    def image(x, y):
        require(np.max((abs(x)+h)**2 + (abs(y)+h)**2) <= (radius**2 * Q**2 // 1),
                'cell outside the analytic radius')
        z = Complex(Interval(x, x), Interval(y, y))
        powers = [Complex(I(1), I(0)), z]
        for _ in range(2, 2*n):
            powers.append(powers[-1] * z)
        rr = z.x * z.x + z.y * z.y
        D = L + A.scale(rr) + Complex(I(b) * powers[n].x, I(0))
        v = (D * z + powers[n-1].conjugate().scale(I(g))
             + E * powers[2*n-1].conjugate())
        # Wirtinger derivatives at the exact cell centre.
        dz = D + A.scale(rr) + powers[n].scale(I(b*n/2))
        db = (A * powers[2] + (z * powers[n-1].conjugate()).scale(I(b*n/2))
              + powers[n-2].conjugate().scale(I(g*(n-1)))
              + (E * powers[2*n-2].conjugate()).scale(I(2*n-1)))
        fx = dz + db
        fy = Complex(db.y + -dz.y, dz.x + -db.x)

        def widen(t, dx, dy):
            margin = ((dx.magnitude() + dy.magnitude()) * h + Q - 1) // Q + remainder
            return Interval(t.lo - margin, t.hi + margin)

        X, Y = widen(v.x, fx.x, fy.x), widen(v.y, fx.y, fy.y)
        source = Complex(Interval(x-h, x+h), Interval(y-h, y+h))
        phase = Complex(X, Y) * source.conjugate()
        # A continuous branch of arg(F(z)/z) on every square.
        if case == 1723:
            require(np.all((phase.x.lo > 0) | (phase.y.lo > 0) | (phase.y.hi < 0)),
                    'possible negative real value')
        else:
            require(np.max(phase.x.hi) < 0, 'left half-plane check')
        return X, Y
    return image


def verify(case, record):
    scale, radius = SETTINGS[case]
    width = Q // scale
    require(width * scale == Q and width % 2 == 0, 'inexact grid')
    source = record['cases'][str(case)]
    params = [F(float.fromhex(v)) for v in source['parameters_hex']]
    require(params == list(map(F, source['parameters'])), 'parameter mismatch')
    evaluate = evaluator(params, radius, width // 2, case)
    C = ceiling(radius * scale)
    size = 2*C
    cells = np.zeros(size * size, dtype=bool)

    def cover(X, Y):
        # One fixed-point unit of slack on all sides proves strict inclusion.
        a, b = (X.lo - 1) // width + C, (X.hi + 1) // width + C
        c, d = (Y.lo - 1) // width + C, (Y.hi + 1) // width + C
        require(a.min() >= 0 and b.max() < size and c.min() >= 0 and d.max() < size,
                'image left the grid')
        for i in range((b-a).max() + 1):
            for j in range((d-c).max() + 1):
                yield np.minimum(a+i, b) * size + np.minimum(c+j, d)

    def mark(indices):
        new = indices[~cells[indices]]
        cells[new] = True
        return new

    def project(indices):
        x = (indices // size - C) * width + width//2
        y = (indices % size - C) * width + width//2
        return evaluate(x, y)

    start = record['start_order'][0]
    require(start == [0.247, 0.193], 'unexpected initial condition')
    initial = [Interval(np.array([F(t)*Q // 1], dtype=np.int64),
                        np.array([ceiling(F(t)*Q)], dtype=np.int64)) for t in start]
    frontier = np.unique(np.concatenate([mark(i) for i in cover(*initial)]))
    while frontier.size:
        new = []
        for j in range(0, frontier.size, 32768):
            new.extend(mark(i) for i in cover(*project(frontier[j:j+32768])))
        frontier = np.unique(np.concatenate(new))

    cells = cells.reshape(size, size)
    # Cells touching at a single corner intersect as closed sets.
    labels, count = ndimage.label(cells, np.ones((3, 3), dtype=int))
    require(not cells[C-1:C+1, C-1:C+1].any(), 'origin in trap')
    # The unmarked component containing zero cannot reach the edge.
    missing, _ = ndimage.label(~cells)  # four neighbours
    hole = missing[C, C]
    require(hole not in missing[[0, -1], :] and hole not in missing[:, [0, -1]],
            'open path from origin to exterior')
    # Each connected component maps into one component. Find it from one cell.
    arrows = {}
    for j in range(1, count+1):
        idx = np.array([(labels == j).argmax()], dtype=np.int64)
        targets = {int(labels.flat[k[0]]) for k in cover(*project(idx))}
        require(len(targets) == 1 and 0 not in targets, 'component image')
        arrows[j] = targets.pop()
    recurrent = set(arrows)
    for _ in range(count):
        recurrent = {arrows[k] for k in recurrent}
    require(len(recurrent) == 1, 'expected one terminal component')
    return_proof(case, params, cells, scale, C)
    result = int(cells.sum()), count, list(arrows.values())
    require(result == EXPECTED[case], 'unexpected trap statistics')
    return result



# Two blocks of oriented parallelograms. After either block one may follow
# either block again. Lower entropy bounds h are verified using the rational
# inequality exp(-h) >= 1 - h + h^2/2 - h^3/6.
BLOCKS = {1723: (1, 37, F(72, 1000)), 14725: (37, 150, F(86, 10000)),
          11450: (56, 616, F(3, 1000))}


@dataclass(frozen=True)
class Point:
    """Gaussian rationals for the periodic-orbit covering proof."""
    x: F
    y: F

    def __add__(self, other):
        return Point(self.x + other.x, self.y + other.y)

    def __sub__(self, other):
        return Point(self.x - other.x, self.y - other.y)

    def __mul__(self, z):
        return Point(self.x*z.x - self.y*z.y, self.x*z.y + self.y*z.x)

    def scaled(self, k):
        return Point(self.x*k, self.y*k)

    def bar(self):
        return Point(self.x, -self.y)

    def norm_bound(self):
        # Denominator of every input point divides 10^18.
        q = 10**18
        return F(1 + isqrt((self.x**2+self.y**2)*q*q // 1), q)

    def cross(self, z):
        return self.x*z.y - self.y*z.x


def return_proof(case, params, cells, scale, C):
    m, k, h = BLOCKS[case]
    path = ROOT / 'records/planar-returns.json'
    data = json.loads(path.read_text(encoding='utf-8'))
    require(data['denominator'] == 10**18, 'frame denominator')
    rows = data['cases'][str(case)]['blocks']
    require([len(a) for a in rows] == [m, k], 'block lengths')
    frames = []
    for row in rows[0] + rows[1]:
        require(len(row) == 6 and all(type(v) is int for v in row), 'frame input')
        p, u, v = (Point(F(a, 10**18), F(b, 10**18))
                   for a, b in zip(row[::2], row[1::2]))
        require(u.cross(v) != 0, 'singular rectangle')
        # The full source box must lie in the previously proved trap.
        ranges = []
        for x, margin in ((p.x, abs(u.x)+abs(v.x)), (p.y, abs(u.y)+abs(v.y))):
            i, j = (x-margin)*scale // 1 + C, (x+margin)*scale // 1 + C
            require(0 <= i <= j < 2*C, 'outside grid')
            ranges.append(slice(i, j+1))
        require(cells[tuple(ranges)].all(), f'outside trap, frame {len(frames)}')
        frames.append((p, u, v))

    # At the first different block, the two paths must separate at once.
    def separated():
        p, u, v = frames[0]
        q, a, b = frames[m]
        return any(abs(w.cross(p-q)) > sum(abs(w.cross(x)) for x in (u,v,a,b))
                   for w in (u,v,a,b))
    require(separated(), 'initial frames must be separated')
    n, l, a, b, g, w, d, re, im = params
    n = int(n)
    A, B = Point(a, d), Point(re, im)
    for i, (z, u, v) in enumerate(frames):
        powers = [Point(1, 0)]
        for _ in range(2*n):
            powers.append(powers[-1]*z)
        rr = z.x**2 + z.y**2
        D = Point(l + b*powers[n].x, w) + A.scaled(rr)
        value = D*z + powers[n-1].bar().scaled(g) + B*powers[2*n-1].bar()
        dz = D + A.scaled(rr) + powers[n].scaled(b*n/2)
        db = (A*powers[2] + (z*powers[n-1].bar()).scaled(b*n/2)
              + powers[n-2].bar().scaled(g*(n-1))
              + (B*powers[2*n-2].bar()).scaled(2*n-1))
        du, dv = (dz*t + db*t.bar() for t in (u, v))
        radius = u.norm_bound() + v.norm_bound()
        R = z.norm_bound() + radius
        terms = [(A.norm_bound(),3), (abs(b),n+1), (abs(g),n-1), (B.norm_bound(),2*n-1)]
        error = radius**2 / 2 * sum(c*j*(j-1)*R**(j-2) for c,j in terms)
        successors = (0, m) if i+1 in (m, m+k) else (i+1,)
        for j in successors:
            center, U, V = frames[j]
            area = abs(U.cross(V))
            offset = value - center
            # Cramer's rule, without division by area.
            require(abs(du.cross(V)) > area + abs(offset.cross(V)) + abs(dv.cross(V))
                    + V.norm_bound()*error, f'horizontal crossing {case} {i} -> {j}')
            require(sum(abs(t.cross(U)) for t in (offset, du, dv))
                    + U.norm_bound()*error < area, f'vertical entry {case} {i} -> {j}')

    low = 1 - h + h**2/2 - h**3/6
    require(0 < low < 1 and low**m + low**k > 1, 'entropy threshold')
    print(f'Case {case}: {m+k+2} crossings, entropy > {h}')


if __name__ == '__main__':
    data = json.loads(DATA.read_text(encoding='utf-8'))
    for case in SETTINGS:
        print(f'Case {case}:', verify(case, data), flush=True)
