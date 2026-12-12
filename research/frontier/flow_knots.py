"""Smooth autonomous flow with linked, knotted solenoid sections in R^8.

The section coordinates are x in R^3, a memory vector and the clock radius.
"sample" iterates the exact model return, not an ODE integration. "check"
also integrates the ambient vector field for a numerical consistency check.
See docs/frontier-flow-knots.md for the proof.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from fractions import Fraction as Q
import json
from math import ceil, cos, exp, gcd, isqrt, log, pi, sin
from pathlib import Path

import numpy as np


RADIUS = Q(12, 5)
OFFSET = Q(13, 20)
DEGREES = (2, 3, 5, 7)
TAU = 2*pi


@dataclass(frozen=True)
class Design:
    """All modulation amplitudes are in hundredths, all angles in radians."""
    name: str
    n: int                         # number of basins
    p: int                         # longitudinal winding
    q: int                         # meridional winding
    j: int                         # local frame rotation
    offsets: tuple[int, ...]       # branch-center frequencies
    twists: tuple[int, ...]        # fiber rotations
    drift: tuple[int, int, int]    # modulation amplitudes in hundredths
    modes: tuple[int, int, int]    # frequencies of modulation


DESIGNS = {
    1: Design("Twin trefoils", 2, 2, 3, -1, (3, -2), (1, -3),
              (0, 0, 0), (0, 0, 0)),
    2: Design("Three cinquefoils", 3, 2, 5, 1, (1, 4, -3), (2, -1, 5),
              (0, 0, 0), (0, 0, 0)),
    3: Design("Crimped rings", 2, 3, -4, 2, (-3, 2), (-2, -1),
              (47, -38, 77), (4, 3, 5)),
    4: Design("Braided handles", 2, 2, 3, 4, (5, 1), (2, -4),
              (-45, 50, -94), (3, 2, 3)),
    5: Design("Six-loop fan", 2, 3, 2, 0, (1, 4), (0, 1),
              (50, 30, 65), (6, 6, 6)),
    6: Design("Interlaced crescents", 3, 2, -3, -2, (3, 2, 1), (2, -3, 4),
              (44, -39, 93), (2, 5, 2)),
    7: Design("Fourfold collar", 4, 2, 3, 2, (1, -2, 2, -1), (-1, 2, 5, -2),
              (-38, 44, -67), (4, 4, 4)),
    8: Design("Opposed loops", 2, 2, 5, -3, (-1, 5), (1, 3),
              (50, 50, 100), (2, 1, 2)),
}


def prime_divisors(n):
    k = 2
    while k*k <= n:
        if n % k == 0:
            yield k
            while n % k == 0:
                n //= k
        k += 1
    if n > 1:
        yield n


def prime(n):
    return n >= 2 and all(n % k != 0 for k in range(2, isqrt(n)+1))


def family(n, q):
    """Infinite family of distinct section embeddings, indexed by n and prime q."""
    if n not in (2, 3, 4) or q < 5 or not prime(q):
        raise ValueError("use 2, 3 or 4 basins and a prime q >= 5")
    return Design(f"{n} links at winding {q}", n, 2, q, 0,
                  (1, -2, 2, -1)[:n], (1, 0, -1, 2)[:n],
                  (0, 0, 0), (0, 0, 0))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def certificate(s):
    """Rational bounds, including an explicit memory multiplier."""
    n, p, q = s.n, s.p, s.q
    require(2 <= n <= len(DEGREES) and p >= 2 and abs(q) >= 2 and
            gcd(p, q) == 1, "invalid companion knots")
    require(len(s.offsets) == len(s.twists) == n, "one pair per basin")
    require(all(abs(a) <= b for a, b in zip(s.drift, (50, 50, 100)))
            and min(s.modes) >= 0, "drift bound")
    width = Q(3, 2*n*p)
    collar = Q(5, 4)
    require(width*collar < Q(2, n*p), "companion clearance")
    require(RADIUS - Q(1, 2) - 1 - width*collar > Q(1, 3), "axis")
    require(RADIUS + Q(1, 2) + 1 + width*collar < 5, "axis")
    L = 6*p + p*sum(s.modes) + abs(q) + abs(s.j) + 2
    B = ceil((1+Q(3*L, p))/width)
    C = []
    for i, d in enumerate(DEGREES[:n]):
        r = Q(1, 2*d)
        require(gcd(d, s.offsets[i]) == 1 and
                OFFSET + collar*r < 1 and
                r*collar < OFFSET*Q(2, d), "inner clearance")
        C.append(2*d*B + 6*abs(s.offsets[i]) + 4*abs(s.twists[i]) + 1)
    U = 3*L + max(C)
    return dict(L=L, B=B, C=C, U=U, memory_denominator=20*B*U)


def permutation_prime(P):
    require(prime(P), "sampling denominator must be prime")
    for d in DEGREES:
        require(P > d and all(pow(d, (P-1)//f, P) != 1
                              for f in prime_divisors(P-1)), "short orbit")


def coverage(s, i, P):
    """Hausdorff bound in displayed section coordinates, before roundoff."""
    d = DEGREES[i]
    r = Q(1, 2*d)
    a = Q(3, 2*s.n*s.p)
    h = OFFSET*abs(s.offsets[i]) + r*abs(s.twists[i])
    K = certificate(s)["L"] + a*h/(d-r)
    return min((2*a*r**k + Q(44, 7*P)*K*d**k, k) for k in range(32))


def embed(s, i, theta, z):
    """Knotted tube H_i, scalar or broadcast arrays, last axis is spatial."""
    phi = s.p*theta
    h, k, l = s.modes
    A, B, C = (v/100 for v in s.drift)
    mu = TAU*i/(s.n*s.p)
    width = 1.5/(s.n*s.p)
    center = A*np.cos(h*phi) + 1j*B*np.sin(k*phi)
    center += np.exp(1j*(s.q*theta + mu + C*np.sin(l*phi)))
    cross = center + width*np.exp(1j*s.j*theta)*z
    rad = float(RADIUS) + cross.real
    return np.stack((rad*np.cos(phi), rad*np.sin(phi), cross.imag), axis=-1)


def model(s, i, theta, z):
    d = DEGREES[i]
    t = d*theta
    w = (float(OFFSET)*np.exp(1j*s.offsets[i]*theta)
         + np.exp(1j*s.twists[i]*theta)*z/(2*d))
    return t, w


def sample(s, i, P=150067):
    """One full modular angular period after 64 initial returns, z_0=0."""
    d = DEGREES[i]
    length = P-1 + 64
    numerators = np.empty(length+1, dtype=np.int64)
    t = 1
    for j in range(length+1):
        numerators[j] = t
        t = d*t % P
    theta = numerators*(TAU/P)
    a = float(OFFSET)*np.exp(1j*s.offsets[i]*theta[:-1])
    b = np.exp(1j*s.twists[i]*theta[:-1])/(2*d)
    z = np.empty_like(a)
    w = 0j
    for j in range(length):
        w = a[j] + b[j]*w
        z[j] = w
    return embed(s, i, theta[65:], z[64:])


def section_cloud(s, P=150067):
    certificate(s)
    permutation_prime(P)
    parts = [sample(s, i, P) for i in range(s.n)]
    return np.vstack(parts), np.repeat(np.arange(s.n, dtype="u1"), P-1)


def unit(t):
    return complex(cos(t), sin(t))


def bump(t):
    """Flat smooth step and derivative."""
    if t <= 0:
        return 0., 0.
    if t >= 1:
        return 1., 0.
    a = exp(-1/t)
    b = exp(-1/(1-t))
    slope = (a/t/t)*b + a*(b/(1-t)/(1-t))
    return a/(a+b), slope/(a+b)**2


def taper(z):
    """Smooth cutoff with radial argument |z|^2, plus its derivative."""
    lo, hi = (9/8)**2, (5/4)**2
    val, rate = bump((abs(z)**2-lo)/(hi-lo))
    return 1-val, -rate/(hi-lo)


class Flow:
    def __init__(self, spec):
        self.spec = spec
        self.bounds = certificate(spec)
        self.width = 1.5/(spec.n*spec.p)
        self.multiplier = 1/self.bounds["memory_denominator"]
        self.rate = log(self.multiplier)

    def coordinates(self, x, image=False):
        """Unique tube coordinates with |z| < 5/4, or None off the tubes.

        Set image=True to invert H o model instead of H. Circular root
        enumeration avoids discontinuities from the chosen atan2 branch.
        """
        s = self.spec
        r = np.hypot(x[0], x[1])
        if r < 1/3 or r > 5:
            return None
        phi = np.arctan2(x[1], x[0])
        h, k, l = s.modes
        A, B, C = (v/100 for v in s.drift)
        xi = complex(r-float(RADIUS)-A*cos(h*phi), x[2]-B*sin(k*phi))
        angle = C*sin(l*phi)
        for u in range(s.p):
            psi = (phi + TAU*u)/s.p
            for i, d in enumerate(DEGREES[:s.n]):
                a = s.q*psi + TAU*i/(s.n*s.p) + angle
                w = (xi-unit(a))*unit(-s.j*psi)/self.width
                if abs(w) >= 1.25:
                    continue
                if not image:
                    return i, psi, w
                for m in range(d):
                    theta = (psi+TAU*m)/d
                    center = float(OFFSET)*unit(s.offsets[i]*theta)
                    z = 2*d*(w-center)*unit(-s.twists[i]*theta)
                    if abs(z) < 1.25:
                        return i, theta, z
                return None
        return None

    def forward(self, x):
        args = self.coordinates(x)
        if args is None:
            return np.zeros(3)
        i, theta, z = args
        return taper(z)[0]*embed(self.spec, i, *model(self.spec, i, theta, z))

    def inverse(self, x):
        args = self.coordinates(x, image=True)
        if args is None:
            return np.zeros(3)
        return taper(args[2])[0]*embed(self.spec, *args)

    def tangent(self, i, theta, z):
        """Columns of DH_i for angle, real part and imaginary part."""
        s = self.spec
        phi = s.p*theta
        h, k, l = s.modes
        A, B, C = (v/100 for v in s.drift)
        a = s.q*theta + TAU*i/(s.n*s.p) + C*sin(l*phi)
        frame = self.width*unit(s.j*theta)
        radius = float(RADIUS) + A*cos(h*phi) + cos(a) + (frame*z).real
        derivative = (s.p*complex(-A*h*sin(h*phi), B*k*cos(k*phi))
                      + 1j*(s.q+s.p*l*C*cos(l*phi))*unit(a)
                      + 1j*s.j*frame*z)
        radial = np.array([cos(phi), sin(phi), 0])
        angular = np.array([-sin(phi), cos(phi), 0])
        def meridian(v):
            return v.real*radial + np.array([0, 0, v.imag])
        return np.column_stack((meridian(derivative)+s.p*radius*angular,
                                meridian(frame), meridian(1j*frame)))

    def differential(self, x, v):
        """Analytic differential D forward(x) v, including the cutoff."""
        args = self.coordinates(x)
        if args is None:
            return np.zeros(3)
        s = self.spec
        i, theta, z = args
        d = DEGREES[i]
        t, w = model(s, i, theta, z)
        dt, du, dv = np.linalg.solve(self.tangent(*args), v)
        dz = complex(du, dv)
        m, j = s.offsets[i], s.twists[i]
        dw = (1j*dt*m*float(OFFSET)*unit(m*theta)
              + unit(j*theta)*(dz + 1j*dt*j*z)/(2*d))
        jac = self.tangent(i, t, w)
        val, rate = taper(z)
        adjust = 2*rate*(z.conjugate()*dz).real
        return (val*(jac @ np.array([d*dt, dw.real, dw.imag]))
                + adjust*embed(s, i, t, w))

    def pulse(self, stage, x, y):
        if stage == 0:
            return np.zeros(3), self.rate*(y+self.forward(x)/(self.multiplier-1))
        if stage == 1:
            return -self.inverse(y), np.zeros(3)
        if stage == 2:
            return (pi/2)*y, -(pi/2)*x
        if stage == 3:
            return -self.differential(self.inverse(x), y), np.zeros(3)
        raise ValueError(stage)

    def field(self, time, state):
        """Autonomous field on all of R^8. The time argument is unused."""
        x, y, w = state[:3], state[3:6], state[6:]
        dw = TAU*np.array([-w[1], w[0]]) + ((1-w@w)/(1+w@w))*w
        r = np.hypot(*w)
        weight = bump(4*r-2)[0]*bump(6-4*r)[0]
        if weight == 0:
            return np.r_[np.zeros(6), dw]
        index = 4*((np.arctan2(w[1], w[0])/TAU) % 1)
        stage = min(3, int(index))
        dx, dy = self.pulse(stage, x, y)
        weight *= 4*bump(index-stage)[1]
        return np.r_[weight*dx, weight*dy, dw]

    def exact_return(self, state):
        """Time-one map inside the certified trapping section."""
        x, y, w = state[:3], state[3:6], state[6:]
        i, theta, z = self.coordinates(x)
        if abs(z) > 1+1e-12 or np.linalg.norm(y) > 1 or w[1] or not .75 <= w[0] <= 1.25:
            raise ValueError("state outside the certified section")
        u = embed(self.spec, i, *model(self.spec, i, theta, z))
        v = self.inverse(u+self.multiplier*y)-x
        # r' = r(1-r^2)/(1+r^2) implies (1/r-r)' = -(1/r-r).
        g = (1/w[0]-w[0])*exp(-1)
        return np.r_[u, v, (np.hypot(g, 2)-g)/2, 0.]


def diagnostics(flow, integrate=False):
    """Numerical cross-check of formulas. No floating test proves a bound."""
    s = flow.spec
    errors = dict(inverse=0., differential=0., time_one=0.)
    direction = np.array([.5, -.2, .4])
    for i, d in enumerate(DEGREES[:s.n]):
        for t in (0., .431, 1.134, 2.101, 4.82, 6.1):
            for radius in (0., .77, 1., 1.17):
                z = radius*unit(t)
                x = embed(s, i, t, z)
                u = embed(s, i, *model(s, i, t, z))
                diff = np.linalg.norm(flow.inverse(u)-taper(z)[0]*x)
                errors["inverse"] = max(errors["inverse"], float(diff))
                h = 2e-7
                finite = (flow.forward(x+h*direction)-flow.forward(x-h*direction))/(2*h)
                exact = flow.differential(x, direction)
                rel = np.linalg.norm(finite-exact)/(1+np.linalg.norm(exact))
                errors["differential"] = max(errors["differential"], float(rel))
        if integrate:
            from scipy.integrate import solve_ivp
            x = embed(s, i, .432, .47+.28j)
            state = np.r_[x, direction, .81+.06*i, 0.]
            expected = flow.exact_return(state)
            sol = solve_ivp(flow.field, (0., 1.), state, method="DOP853",
                            rtol=2e-12, atol=1e-13, max_step=.005)
            require(sol.success, "ambient integration")
            error = np.linalg.norm(sol.y[:, -1]-expected)
            errors["time_one"] = max(errors["time_one"], float(error))
    require(errors["inverse"] < 1e-8 and errors["differential"] < 1e-4 and
            errors["time_one"] < 1e-7, errors)
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["check", "sample"])
    parser.add_argument("--cases", nargs="+", type=int, default=sorted(DESIGNS))
    parser.add_argument("--out", type=Path)
    parser.add_argument("--prime", type=int, default=150067)
    parser.add_argument("--integrate", action="store_true")
    args = parser.parse_args()
    if args.command == "sample" and not args.out:
        parser.error("sample requires --out and a destination outside the repository")
    arrays = {}
    permutation_prime(args.prime)
    for case in args.cases:
        s = DESIGNS[case]
        report = {"case": case, "name": s.name, **certificate(s)}
        report["coverage"] = [(float(v), k) for v, k in
                              (coverage(s, i, args.prime) for i in range(s.n))]
        if args.command == "check":
            report["diagnostics"] = diagnostics(Flow(s), args.integrate)
        else:
            points, labels = section_cloud(s, args.prime)
            arrays[f"case_{case}"] = points
            arrays[f"labels_{case}"] = labels
            report["samples"] = len(points)
        print(json.dumps(report), flush=True)
    if arrays:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(args.out, **arrays)


if __name__ == "__main__":
    main()
