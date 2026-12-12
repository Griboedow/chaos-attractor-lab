"""Contracting inverse branches inside the three archived multiring traps.

Only python-flint 0.9.0 is required. Branch signs are guesses for Newton
iterations. Every map evaluation, inverse cover and separation is rechecked.
"""
import argparse
from collections import Counter
import json
from pathlib import Path

from flint import acb, arb as A, arb_mat as Mat, ctx

ROOT = Path(__file__).resolve().parents[2]
TRAPS = ROOT / "results/wow_search_20261122/symmetry/annuli.json"
BRANCHES = ROOT / "records/frontier-product-rings.json"

I = Mat([[1, 0], [0, 1]])
ZERO = Mat([[0], [0]])
E1 = Mat([[1], [0]])


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


def col(z):
    return Mat([[z.real], [z.imag]])


def point(v):
    return acb(v[0, 0], v[1, 0])


def columns(a, b):
    return Mat([[a.real, b.real], [a.imag, b.imag]])


def mid(z):
    return acb(z.real.mid(), z.imag.mid())


def absolute(M):
    return Mat([[v.abs_upper() for v in row] for row in M.tolist()])


def symmetric(M):
    return Mat([[A(0, v.abs_upper()) for v in row] for row in M.tolist()])


def row_bound(M):
    return max(sum(v.abs_upper() for v in row).upper() for row in M.tolist())


def bound(v):
    a, b = v.entries()
    return max(a.abs_upper(), b.abs_upper())


def inverse(M):
    a, b, c, d = M.entries()
    det = a*d-b*c
    need(abs(det) > 0, "Singular coordinate matrix")
    return Mat([[d, -b], [-c, a]]) * (1/det)


def chart(v):
    z = point(v)
    u = mid(z / abs(z))
    return columns(u, acb(0, 1)*u)


def eigenframe(T):
    """Choose a point basis. Its spectral interpretation is unnecessary."""
    a, b, c, d = T.entries()
    t = (a+d)/2
    h = (a-d)*(a-d)/4+b*c
    if h > 0:
        l = h.sqrt()
        if t < 0:
            l = -l
        u = acb(b, t-l-a)
        v = acb(b, t+l-a)
        return columns(mid(u/abs(u)), mid(v/abs(v)))
    need(h < 0, "Repeated eigenvalue")
    return Mat([[b, 0], [t-a, (-h).sqrt()]]).mid()


class Case:
    def __init__(self, row, proposal):
        n, l, a, b, g, w, h, r, t = map(float.fromhex, row["binary64_hex"])
        need(n.is_integer() and n >= 3, "Symmetry order")
        self.n = int(n)
        self.l, self.a = acb(l, w), acb(a, h)
        self.b, self.g, self.high = A(b), A(g), acb(r, t)
        self.rings = [tuple(map(A, x)) for x in row["annuli"]]
        self.q = len(self.rings)
        self.m = proposal["length"]
        self.j = proposal["turn"]
        self.base = proposal["base"]
        self.fold = proposal["fold"]
        need(type(self.m) is int and self.m > 0 and self.m % self.q == 0, "Block length")
        need(type(self.j) is int and 0 <= self.base < self.m, "Rotation or phase")
        self.rotations = []
        for k in range(self.n):
            sine, cosine = (2*A(k)/self.n).sin_cos_pi()
            self.rotations.append(acb(cosine, sine))
        self.turn = self.rotations[-self.j % self.n]
        self.initialize(*proposal["seed"])
        M = I
        for j in range(self.m):
            M = (self.J[(self.base+j) % self.m]*M).mid()
        self.B = eigenframe(M) * Mat([[1, 0], [0, A(proposal["aspect"])]])
        self.Bi = inverse(self.B)
        self.c = self.orbit[self.base]
        self.delta = A(proposal["radius"])
        need(self.delta > 0, "Base radius")
        self.r0 = Mat([[self.delta], [self.delta]])
        self.base_box = self.c + point(self.B*symmetric(self.r0))
        self.inside(self.base_box, self.base)
        for turn in self.rotations[1:]:
            need(abs(self.base_box-turn*self.base_box) > 0, "Base copies overlap")

    def inside(self, z, phase):
        lo, hi = self.rings[phase % self.q]
        need(lo < abs(z) < hi, ("Outside trapping annulus", phase))

    def jet(self, z, phase):
        n = self.n
        u = z.conjugate()
        v = u**(n-2)
        v1 = u*v
        zn = z**n
        rr = z.real*z.real+z.imag*z.imag
        scale = self.l+self.a*rr+self.b*zn.real
        f = scale*z+self.g*v1+self.high*u*v1*v1
        dz = scale+self.a*rr+(n*self.b/2)*zn
        du = self.a*z*z+(n*self.b/2)*z*v1+self.g*(n-1)*v+self.high*(2*n-1)*v1*v1
        a, b = dz+du, acb(0, 1)*(dz-du)
        if phase == self.m-1:
            return self.turn*f, columns(self.turn*a, self.turn*b)
        return f, columns(a, b)

    def curvature(self, z, T, P, phase):
        """Enclose P D^2 f(z)[T_i,T_j] for both coordinate directions."""
        n = self.n
        u = z.conjugate()
        v = u**(n-2)
        zz = 2*self.a*u+(self.b*n*(n+1)/2)*(z**(n-1))
        zu = 2*self.a*z+(self.b*n/2)*(v*u)
        uu = ((self.b*n*(n-1)/2)*z*v+self.g*(n-1)*(n-2)*(u**(n-3))
              + self.high*(2*n-1)*(2*n-2)*v*v*u)
        p = acb(T[0, 0], T[1, 0])
        q = acb(T[0, 1], T[1, 1])

        def second(s, t):
            w = s*t
            h = zz*w+2*zu*(s*t.conjugate()).real+uu*w.conjugate()
            if phase == self.m-1:
                h = self.turn*h
            return point(P*col(h))

        a, b, c = second(p, p), second(p, q), second(q, q)
        return absolute(columns(a, b)), absolute(columns(b, c))

    def initialize(self, x, y):
        """Propose a reference orbit. Nothing relies on exact recurrence."""
        c = acb(x, y)
        for _ in range(10):
            orbit, jacobians, M, z = [], [], I, c
            for phase in range(self.m):
                orbit.append(z)
                f, D = self.jet(z, phase)
                jacobians.append(D.mid())
                M = (D*M).mid()
                z = mid(f)
            if abs(z-c) < A("1e-44"):
                break
            c = mid(c-point(inverse(M-I)*col(z-c)))
        self.orbit, self.J = orbit, jacobians

    def propose(self, x, phase, step, word):
        if step > len(word)*self.q:
            z = self.orbit[phase]
        else:
            y = x/self.turn if phase == self.m-1 else x
            lo, hi = self.rings[phase % self.q]
            radius = (lo+hi)/2
            direction = y/(self.l+self.a*radius*radius)
            if phase % self.q == self.fold:
                radius = hi if word[(step-1)//self.q] == "H" else lo
            z = mid(direction*radius/abs(direction))
        for _ in range(25):
            f, D = self.jet(z, phase)
            if abs(f-x) < A("1e-40"):
                return z, f, D
            move = point(inverse(D)*col(f-x))
            if abs(move) > A("0.034"):
                move = move*(A("0.034")/abs(move))
            z = mid(z-move)
        raise ArithmeticError(("Proposal failed", step, phase))

    def disjoint(self, z, T, radius, err, S):
        """Separate an intermediate inverse image from every rotated base."""
        box = z + point(T*symmetric(radius))
        if abs(abs(box)-abs(self.base_box)) > 0:
            return True
        for turn in self.rotations:
            if abs(turn*box-self.base_box) > 0:
                continue
            delta = self.Bi*col(turn*z-self.c)
            V = self.Bi*columns(turn, acb(0, 1)*turn)*T
            size = absolute(V)*err+absolute(V*S)*self.r0
            if not any(abs(u) > v+self.delta for u, v in zip(delta.entries(), size.entries())):
                return False
        return True

    def cover(self, x, R, prev, phase, step, word):
        """Enclose one inverse step, rotating the coordinates along the first column."""
        z, f, D = self.propose(x, phase, step, word)
        T = chart(inverse(D)*R*E1)
        C = (inverse(T)*inverse(D)*R).mid()
        P = C*inverse(R)
        offset = absolute(P*col(f-x))
        center = offset+absolute(C)*prev
        E0 = absolute(I-P*D*T)
        trial = center
        for _ in range(10):
            padding = bound(trial)/10000 + A("1e-44")
            r = Mat([[(v.abs_upper()*A("1.2")+padding).upper()] for v in trial.entries()])
            box = z+point(T*symmetric(r))
            M1, M2 = self.curvature(box, T, P, phase)
            E = E0+M1*r[0, 0]+M2*r[1, 0]
            trial = center+E*r
            if all(u < v for u, v in zip(trial.entries(), r.entries())):
                self.inside(box, phase)
                return z, T, C, E, offset
        raise ArithmeticError(("Inverse cover failed", step, phase))

    def branch(self, proposal):
        blocks, word = proposal["blocks"], proposal["word"]
        need(type(blocks) is int and blocks > 0 and set(word) <= {"L", "H"}, "Branch format")
        steps = blocks*self.m
        x, R, prev = self.c, self.B, self.r0
        S, err = I, ZERO
        history = []
        first = True
        area = A(1)
        for step in range(1, steps+1):
            phase = (self.base-step) % self.m
            z, T, C, E, offset = self.cover(x, R, prev, phase, step, word)
            # A common enclosure for the derivative correction and center error.
            U = absolute(inverse(I-E))
            det = (I+symmetric(E)).det()
            need(abs(det) > 0, "Derivative determinant")
            area = (area*abs(C.det()/det)).upper()
            central = C*S
            S = central+symmetric(U*(E*absolute(central)))
            err = U*(offset+absolute(C)*err)
            prev = err+absolute(S)*self.r0
            x, R = z, T
            history.append(abs(x+point(R*symmetric(prev))))
            if step < steps:
                first &= self.disjoint(x, R, prev, err, S)
        M = self.Bi*R
        lip = row_bound(M*S)
        inclusion = bound(self.Bi*col(x-self.c))+bound(absolute(M)*err)+lip*self.delta
        need(lip < 1 and inclusion < self.delta, ("Final return failed", steps, float(inclusion)))
        return history, lip, first, (area*abs(M.det())).upper()


# Loop lengths and multiplicities, min first-return count, a second first
# return in blocks, uniform expansion rate and sum of area factors.
EXPECTED = {
    "205188": ({117: 1, 234: 4, 351: 57}, 50, 2, "0.0000368", "0.000002"),
    "5529": ({416: 1, 1248: 1, 1664: 16}, 18, 3, "0.0004405", "0.00434"),
    "202080": ({255: 1, 2040: 1, 2295: 2, 2550: 1, 2805: 4, 3060: 2},
               2, 11, "0.0001681", "0.03118"),
}


def verify(case, coeff, proposal):
    model = Case(coeff, proposal)
    expected, count, second, rate, area_limit = EXPECTED[case]
    histories, areas, first_returns = [], [], []
    for i, record in enumerate(proposal["returns"]):
        history, lip, first, area = model.branch(record)
        need(lip*(len(history)*A(rate)).exp() < 1, ("Insufficient expansion", i))
        if first:
            first_returns.append(record["blocks"])
        # Compare from the end of the forward loop, removing common suffixes.
        for old in histories:
            need(any(abs(u-v) > A("1e-6") for u, v in zip(history, old)), ("Indistinct paths", i))
        areas.append(area)
        histories.append(history)
    lengths = Counter(map(len, histories))
    need(lengths == expected, "Loop counts")
    need(len(first_returns) >= count and {1, second} <= set(first_returns), "First returns")
    need(sum(areas) < A(area_limit), "Area bound")
    h = A(proposal["entropy"])
    need(h > 0 and sum((-len(t)*h).exp() for t in histories) > 1, "Entropy comparison")
    print(f"Case {case}, {len(histories)} loops, {len(first_returns)} first returns, "
          f"h > {proposal['entropy']}, expansion rate > {rate}, area sum < {area_limit}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=EXPECTED)
    case = parser.parse_args().case
    ctx.prec = 220
    data = json.loads(TRAPS.read_text(encoding="utf-8"))
    rows = json.loads(BRANCHES.read_text(encoding="utf-8"))
    need(set(rows) == set(EXPECTED), "Case list")
    for number in [case] if case else rows:
        verify(number, data[number], rows[number])


if __name__ == "__main__":
    main()
