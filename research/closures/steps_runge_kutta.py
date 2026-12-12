"""Full-state persistence and period exclusions for the archived RK controllers.

Run with Python 3.12 and SymPy. All polynomial tests and comparisons are exact.
See docs/step-closures.md. The strict-block proof includes both decisions at
the acceptance threshold. No simulation or numerical root finding is used.
"""
from fractions import Fraction as Q
import json
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
X, Y = sp.symbols("x y")
CASES = {23: (381, 883), 45: (335, 448)}
# Half-open decimal cells, in units of 1/1000. Require strict enclosure.
POSITIVE_CELLS = {381: [1138, 1727, 2843, 3426], 883: [],
                  335: [1262, 3115, 3554], 448: []}


def require(test, message):
    if not test:
        raise ValueError(message)


def positive(p, left=0, right=sp.oo):
    p = sp.Poly(p, X, domain=sp.QQ)
    require(p.eval(left) > 0 and p.count_roots(left, right) == 0,
            f"Positivity failed on [{left},{right}]: {p}")


def polynomials(method, zeta):
    R = [1, 1, Q(1, 2), Q(1, 6)]
    E = [0, 0, 0, Q(1, 48), Q(1, 48)]
    if method == 45:
        R += [Q(1, 24), Q(1, 120), Q(1, 600)]
        E = [0]*5 + [Q(v, 120000) for v in (97, -39, 5)]
    # lambda**n = a[n] + b[n]*lambda, lambda**2 = -1-2*zeta*lambda
    p = [(1, 0), (0, 1)]
    for _ in range(2*len(E)):
        p.append(tuple(-2*zeta*b-a for a, b in zip(p[-2], p[-1])))

    def norm2(coeff):
        a, b = [sum(v*p[i][j]*X**i for i, v in enumerate(coeff)) for j in (0, 1)]
        return sp.Poly(a**2-2*zeta*a*b+b**2, X, domain=sp.QQ)

    product = [sum(v*w*p[i+j][k]*X**i*Y**j
                   for i, v in enumerate(R) for j, w in enumerate(R)) for k in (0, 1)]
    return norm2(R), norm2(E), product


def cycles(number, product):
    f, g = product[0]-1, product[1]
    # Both accepted steps are positive roots of this same resultant.
    poly = sp.Poly(sp.resultant(f, g, Y), X, domain=sp.QQ)
    require(not poly.is_zero, "zero resultant")
    roots = poly.intervals(eps=sp.Rational(1, 10**6), inf=0)
    strict = [(lo, hi) for (lo, hi), _ in roots if hi > 0]
    cells = POSITIVE_CELLS[number]
    require(len(strict) == len(cells), "number of candidate steps changed")
    for (lo, hi), j in zip(strict, cells):
        require(j < 1000*lo <= 1000*hi < j+1, "wrong isolating interval")
    for (_, hi), (lo, _) in zip(strict, strict[1:]):
        require(10*hi < 9*lo, "two distinct roots may have admissible ratio")
    # A repeated step could only work at a common root on the diagonal.
    diagonal = sp.gcd(sp.Poly(f.subs(Y, X), X), sp.Poly(g.subs(Y, X), X))
    require(diagonal.monic() == sp.Poly(X, X, domain=sp.QQ), "nontrivial diagonal")
    return cells


def gain_tests(method):
    power = 3 if method == 23 else 5
    safety, shrink = Q(9, 10), Q(1, 5)
    require(safety <= Q(0.9) < 1 and shrink <= Q(0.2) < 1, "rounded limits")

    def bound(t):
        # Upper bound on |E(t lambda)|/t**power, nondecreasing in t.
        return (1+t)/Q(48) if power == 3 else (5*t*t+39*t+97)/Q(120000)

    for t, limit in [(Q(4, 5), 1), (Q(3, 25), (safety/2)**power)]:
        require(40*bound(t)*t**power < limit, "small steps")
    require(safety*shrink*Q(4, 5) > Q(1, 10) and safety*Q(3, 25) > Q(1, 10),
            "proposal floor")
    free = safety**power/(4*bound(5)*10**(power-3))
    rejected = safety**(power+3)/(4*bound(25)*5**(power-3))
    require(min(free, rejected) > Q(3, 25), "weighted minimum")
    require(Q(3, 25)/50000 > Q(2, 10**6), "floor")
    require(12*(safety/2)**3 > Q(27, 25), "large-step gain")
    e100 = Q(100**3*99, 48) if power == 3 else Q(100**7, 24000)
    require(e100*Q(2, 10**6) > 2+Q(10, 10000), "upper trial bound")


def verify(method, row):
    number = row['id']
    zeta, rho = map(Q, row['params'])
    require(0 < zeta < Q(24, 25) and 0 <= rho < Q(1, 100000), "input range")
    q, p, logh = map(Q, row["start"])
    r2 = q*q+2*zeta*q*p+p*p
    # 0 < log h < 2 gives 1 < h < 9 by e < 3.
    require(Q(1, 10000) < r2 < 100 and 0 < logh < 2, "portrait start")
    R, E, product = polynomials(method, zeta)
    H = 2 if method == 23 else Q(33, 10)
    positive((1-R).exquo(sp.Poly(X, X, domain=sp.QQ)), 0, H)
    positive(16*E-R, H)
    positive(R-144, 5)
    positive(R-Q(1, 50)**2)
    positive(R.as_expr()-sp.Rational(9, 4)*(X/10)**6, 0, 5)
    # Threshold output exclusions use an improved eventual proposal floor.
    # Bound r by M, E_t/t**power by b through t=5*f, and w <= 4*r*E_t.
    exponent = 3 if method == 23 else 5
    M, f = {381: (10, Q(1, 2)), 883: (5, Q(4, 5))}.get(number, (10, Q(6, 5)))
    if number == 883:
        cut = Q(12, 5)
        positive((1-R).exquo(sp.Poly(X, X, domain=sp.QQ)), 0, cut)
        positive(Q(12, 5)**2*E-R, cut)
        require(Q(12, 5)*Q(2001, 1000) < M, "refined radius")
    b = {381: Q(8, 100), 883: Q(65, 1000)}.get(number, Q(1, 200))
    reduced = E.exquo(sp.Poly(X**(2*exponent), X, domain=sp.QQ))
    positive(b*b-reduced, 0, 5*f)
    require(4*M*b*f**exponent < Q(9, 10)**exponent, "threshold floor")
    cells = cycles(number, product)
    print(f"RK{method} Case {number}: strict block, no periods 1 or 2. "
          f"Positive resultant cells {cells}")


if __name__ == "__main__":
    for method, ids in CASES.items():
        gain_tests(method)
        path = ROOT/f"results/rk{method}-controller/oscillator/render/analysis.json"
        runs = json.loads(path.read_text(encoding="utf-8"))["runs"]
        require(tuple(row["id"] for row in runs) == ids, "wrong archive")
        for row in runs:
            verify(method, row)
