"""Exact identities for the single-trajectory theorem, using only SymPy."""

from itertools import product

import sympy as sp


def zero(expr):
    assert sp.simplify(expr) == 0, expr


def signs():
    a, c, f, g, h, j = sp.symbols("a c f g h j")
    identity = sp.eye(2)
    flip = sp.Matrix([[0, 1], [1, 0]])
    hidden = sp.Matrix([[a, c], [c, a]])
    assert hidden - a * identity == c * flip
    zero((f*h + g*j)/2 - (f + g)*(h + j)/4 - (f - g)*(h - j)/4)
    for gates in product([0, 1], repeat=5):
        state = 0
        for bit in gates:
            state = (flip**(state ^ bit) * identity[:, state])[1, 0]
            state = int(state)
            assert state == bit


def mehler():
    x, y = sp.symbols("x y", real=True)
    k, t, d = sp.symbols("k t d", positive=True)
    r = sp.exp(-k*t)
    power = k * (2*r*x*y - r**2*(x**2+y**2))/(1-r**2)
    zero(power - k*y**2 + k*(y-r*x)**2/(1-r**2))
    zero(power.subs(y, x/r) - k*x**2)
    zero(power.subs(y, x) - 2*k*r*x*x/(1+r))
    zero(sp.diff(2*k*r/(1+r), t).subs(t, 0) + k**2/2)
    zero(sp.limit(t*sp.diff(power, x), t, 0) + x-y)
    zero(sp.limit(t*sp.diff(power, y), t, 0) - x+y)
    tau = (1/r**2 - 1)/(2*k)
    zero(power.subs(y, -y) - power + 2*x*y/(r*tau))

    # Off-diagonal parity block, including the weighted adjoint in y.
    ax, ay, cx, cy, day = sp.symbols("ax ay cx cy day")
    pre = -ay*sp.diff(power, y) + cy-day+2*k*y*ay
    full = ax*(sp.diff(pre, x) + pre*sp.diff(power, x)) + cx*pre
    zero(sp.limit(t*t*full, t, 0) - (x-y)**2*ax*ay)
    zero(sp.limit(t*full.subs(ax, 0), t, 0) + (x-y)*cx*ay)

    # Squared heights are grouped by a Vandermonde system.
    heights = [-7, -4, -1, 1, 5, 7]
    masses = [sp.Rational(3*i+1, 17) for i in range(len(heights))]
    nodes = sorted(set(z*z for z in heights))
    moments = sp.Matrix([sum(w*w*z**(2*n) for z, w in zip(heights, masses))
                         for n in range(len(nodes))])
    vandermonde = sp.Matrix([[node**n for node in nodes] for n in range(len(nodes))])
    grouped = vandermonde.inv()*moments
    for node, val in zip(nodes, grouped):
        zero(val-sum(w*w for z, w in zip(heights, masses) if z*z == node))
    # Normalized Hermite convention for variance 1/(2k).
    for n in range(10):
        poly = sp.hermite_prob(n, sp.sqrt(2*k)*x)
        zero(poly.diff(x, 2)/2 - k*x*poly.diff(x) + n*k*poly)
        zero(poly.subs(x, -x)-(-1)**n*poly)


def operators():
    x, y, z, k = sp.symbols("x y z k", real=True)
    coords = (x, y, z)

    def ou(f, args=coords):
        return sum(f.diff(p, 2)/2 - k*p*f.diff(p) for p in args)

    def drift(f, beta):
        return sum(b*f.diff(p) for p, b in zip(coords, beta))

    def divg(beta):
        return sum(b.diff(p)-2*k*p*b for p, b in zip(coords, beta))

    def potential(beta):
        return -(divg(beta[:2]) + sum(b*b for b in beta[:2]))/2

    def vertical(f, beta):
        return ou(f, (z,)) + beta[2]*f.diff(z) + potential(beta)*f

    phi, f, bx, by, bz, density = [
        sp.Function(name)(*coords) for name in ("phi", "f", "bx", "by", "bz", "A")]
    beta = (bx, by, bz)
    corrected = [b+phi.diff(p) for b, p in zip(beta, coords)]
    zero(sp.exp(phi)*vertical(sp.exp(-phi)*f, corrected)-vertical(f, beta)
         + f*sp.exp(-phi)*(ou(sp.exp(phi)) + drift(sp.exp(phi), beta)))

    # At zero flux defect the adjoint drift is grad(log A) - beta.
    reverse = [density.diff(p)/density-b for p, b in zip(coords, beta)]
    weighted = [density*b for b in beta]
    zero(ou(density*f) - divg([b*f for b in weighted])
         - density*(ou(f)+drift(f, reverse)) - f*(ou(density)-divg(weighted)))
    zero(reverse[1].diff(x)-reverse[0].diff(y)+by.diff(x)-bx.diff(y))

    # Quadratic Taylor jet of the straight-segment integral.
    pre = 0
    a, b = sp.symbols("a b")
    for step, u in zip((a, b), beta):
        pre += step*(u+(a*u.diff(x)+b*u.diff(y))/2)
    test = sp.exp(-pre)
    value = sum(test.diff(q, 2)/2 + (u - k*p)*test.diff(q)
                for q, p, u in zip((a, b), (x, y), beta)).subs({a: 0, b: 0})
    zero(value - potential(beta))


if __name__ == "__main__":
    signs()
    mehler()
    operators()
    print("Sign exchange, Mehler kernel, height weights, Hermite basis, gauge and reversal passed.")
