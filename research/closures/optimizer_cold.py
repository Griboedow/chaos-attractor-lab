"""Rigorous infinite tails for the real recurrences with the registered cold starts."""
import json
from pathlib import Path

from flint import arb as A, arb_mat as Matrix, ctx

ROOT = Path(__file__).resolve().parents[2] / "results"
ctx.prec = 256


def require(condition):
    if not condition:
        raise ValueError("tail certificate failed")


def enclose(number):
    return A(str(number)).union(A(float(number)))


def cold_start(params, x, m, v, lo, hi):
    smooth = len(params) == 4
    b, c, e = params[:3]
    for i in range(1, 13):
        m = b*m + (1-b)*x
        if smooth:
            v -= (1-c)*(params[3]*(v-x*x)).tanh()*x*x
            d = (v.sqrt()+e)*(1-b**i)/(1-c**i).sqrt()
        else:
            require(v > x*x or v < x*x)
            v -= (1-c)*(1 if v > x*x else -1)*x*x
            d = ((v/(1-c**i)).sqrt()+e)*(1-b**i)
        x -= m/d
    q, rho, w = A(".96"), A(".0035"), A("1.1")
    require(abs(x) < rho and abs(m) < w*rho)
    require(lo + rho**2/(1-q*q) < v < hi and lo > rho**2)
    d = (lo.sqrt()+e)*(1-b**13)
    D = (hi.sqrt()+e)/(1-c**13).sqrt()
    require(D < 1-b and (1-b+w*b)/d-1 < q and (1-b+w*b)/w < q)


def two_bias_laws():
    record = json.loads((ROOT / "yogi-tanh/upstream/analysis.json").read_text())["runs"][0]
    require(record["id"] == 2850)
    params = [enclose(x).union(enclose(y))
              for x, y in zip(record["parameters"], record["scout_parameters"], strict=True)]
    require(0 < enclose(record["initial"][2]) < A("1e-6") and A("1e-5")/params[3] < A("1e-6"))
    for j in range(1024):
        cold_start(params, enclose(.73), A(0), A(j).union(A(j+1))/1024000000,
                   A(".268"), A(".270"))
    optax = json.loads((ROOT / "yogi-geometry/upstream02/protocol.json").read_text())
    require(optax["ids"][0] == 44)
    initial = [enclose(x).union(A(y)) for x, y in zip(optax["normalized_initial_state"][0],
                                                     (".73", ".0001", ".01"), strict=True)]
    cold_start(list(map(enclose, optax["parameters"][0])), *initial, A(".268"), A(".270"))


def exact_promoted():
    packet = json.loads((ROOT / "yogi-geometry/boundary-audit/analysis.json").read_text())
    require(packet["id"] == 7591)
    b, c, e = map(A, packet["parameters"])
    x, m, v = map(A, packet["start"])
    require(v < x*x)
    with ctx.workprec(800):
        for _ in range(200):
            m = b*m+(1-b)*x
            require(v > x*x or v < x*x)
            v -= (1-c)*(1 if v > x*x else -1)*x*x
            x -= m/(v.sqrt()+e)
    lo, hi = A(".0280522"), A(".0280523")
    rho, q = A("1e-9"), A(".75")
    require(abs(x) < rho and 4*abs(m) < rho and lo+20*rho**2/(1-q*q) < v < hi)
    d = lo.union(hi).sqrt()+e
    Q = Matrix([[1-(1-b)/d, -b/(4*d)], [4*(1-b), b]])
    P = Matrix([[1, 0], [0, 1]])
    for n in range(1, 6):
        P = Q*P
        bound = 2 if n < 5 else q
        for i in range(2):
            require(abs(P[i, 0])+abs(P[i, 1]) < bound)


if __name__ == "__main__":
    two_bias_laws()
    exact_promoted()
    print("Fixed-line convergence for Cases 2850 and 44 with bias, and exact promoted Case 7591.")
