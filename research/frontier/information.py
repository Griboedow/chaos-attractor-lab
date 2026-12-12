"""Exact finite tests for docs/frontier-information.md.

No dynamical trajectory is simulated. The oracle search is a finite decision
tree over every distinct linear request, including repeated requests. Additive
constants merely permute the received letters, even with noisy replacement.
"""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from math import comb

from five import apply, trace, triangular, vectors


def requests(p, k):
    """Enumerate possible output lists indexed by all hidden states."""
    V = vectors(p, k)
    states = list(product(triangular(p, k), V))
    types = [trace(C, p) for C, u in states]
    queries = []
    for v in V:
        columns = [tuple((a - b) % p for a, b in zip(u, apply(C, v, p)))
                   for C, u in states]
        queries.extend(tuple(row[i] for row in columns) for i in range(k))
        queries.append(tuple(sum(row) % p for row in columns))
    return types, list(dict.fromkeys(queries))


def adaptive_binary(rho):
    """Bayes-optimal adaptive search with integer likelihood numerators."""
    k = p = 2
    b = k * (k + 3) // 2
    types, queries = requests(p, k)
    assert len(types) == p**b and len(queries) == 10
    beta = rho + (1 - rho) / p
    a, d = beta.numerator, beta.denominator
    likelihoods = [[tuple(a if z == y else d - a for z in col)
                    for y in range(p)] for col in queries]

    @lru_cache(None)
    def opt(weights, depth):
        if not depth:
            x = sum(w for w, t in zip(weights, types) if t == 0)
            return max(x, sum(weights) - x), max(weights)
        best_t = best_z = 0
        for query in likelihoods:
            t = z = 0
            for letter in query:
                new = tuple(w * a for w, a in zip(weights, letter))
                tv, zv = opt(new, depth - 1)
                t += tv
                z += zv
            best_t = max(best_t, t)
            best_z = max(best_z, z)
        return best_t, best_z

    for q in range(b + 1):
        tn, zn = opt((1,) * p**b, q)
        denominator = p**b * d**q
        t, z = Q(tn, denominator), Q(zn, denominator)
        assert z == (p * beta)**q / p**b
        tail = sum((comb(q, j) * rho**j * (1 - rho)**(q - j)
                    for j in range(k + 1, q + 1)), Q(0))
        cap = Q(1, p) + (1 - Q(1, p)) * tail
        assert t <= cap
        if q <= k + 1:
            assert t == cap
        if q == k + 2:
            assert t == (1 + rho**(k + 1)) / 2
        if q == k + 3:
            majority = (1 + rho**(k + 1) * (3 - rho*rho) / 2) / 2
            assert t == majority  # This finite case only.
        if rho == Q(4, 5) and q >= 3:
            assert t == (Q(189, 250), Q(189, 250), Q(5013, 6250))[q - 3]
        print(f"rho={rho}, q={q}: optimal type={t}, label={z}")
    opt.cache_clear()


def rank(A, p):
    rows = [list(r) for r in A]
    pivot = 0
    for j in range(len(rows[0])):
        i = next((i for i in range(pivot, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[pivot], rows[i] = rows[i], rows[pivot]
        v = rows[pivot]
        inv = pow(v[j], -1, p)
        for i in range(pivot + 1, len(rows)):
            m = rows[i][j] * inv
            rows[i] = [(x - m * y) % p for x, y in zip(rows[i], v)]
        pivot += 1
    return pivot


def test_threshold(p, k):
    """Check all request multisets through threshold, without branching on noise."""
    unit = [tuple(int(i == j) for j in range(k)) for i in range(k)]
    pairs = [(i, j) for i in range(k) for j in range(i, k)]
    tr = (0,) * k + tuple(int(i == j) for i, j in pairs)
    rows = sorted({u + tuple(-u[i] * v[j] % p for i, j in pairs)
                   for u in unit + [(1,) * k] for v in vectors(p, k)})
    assert rank(rows, p) == len(tr)
    count = 0
    for A in combinations_with_replacement(rows, k):
        assert rank(A + (tr,), p) == rank(A, p) + 1
    for A in combinations_with_replacement(rows, k + 1):
        dim = rank(A, p)
        if rank(A + (tr,), p) == dim:
            assert dim == k + 1
            count += 1
    assert count
    print(f"p={p}, k={k}: {count} informative multisets at threshold")


def paired_perturbations(p, k):
    """Test every frame shift v on the proposed hidden directions."""
    directions = []
    for j in range(1, k, 2):
        C = [[0] * k for _ in range(k)]
        C[j][j], C[j-1][j] = 1, p-1
        assert trace(C, p) == 1
        directions.append(C)
    for v in vectors(p, k):
        changes = [apply(C, v, p) for C in directions]
        assert all(sum(d) % p == 0 for d in changes)
        assert all(sum(bool(x) for x in row) <= 1 for row in zip(*changes))
    print(f"p={p}, k={k}: {p**k} shifts, paired directions passed")


def posterior_evidence(p, rho):
    """Exact symmetrized information in units of log(r), adaptive example."""
    gamma = (1 - rho) / p
    ratio = (gamma + rho) / gamma
    powers = {ratio**j: j for j in range(-4, 5)}
    evidence = total = active = Q(0)
    for path in vectors(p, 4):
        counts = [0, 0]
        joint = {}
        for x in vectors(p, 2):
            w = Q(1, p*p)
            for i, y in enumerate(path):
                j = sum(path[:i]) % 3
                color = x[j] if j < 2 else 0
                w *= gamma + rho * (y == color)
                if x == (0, 0) and j < 2:
                    counts[j] += 1
            joint[x] = w
        mass = sum(joint.values())
        total += mass
        active += mass * sum(counts)
        marg = [[sum(w for x, w in joint.items() if x[i] == z) / mass
                 for z in range(p)] for i in range(2)]
        for (x, y), w in joint.items():
            assert w == mass * marg[0][x] * marg[1][y]
        for row in marg:
            evidence += mass * sum(x * powers[x/y] / p for x in row for y in row)
    assert total == 1
    assert evidence == active * rho * Q(p-1, p)
    print(f"p={p}, rho={rho}: adaptive posterior identity passed")


def two_scales():
    """Product example for discrete integer times, including a static phase.

    Binary bi-infinite shift with coordinate weights 2^-j at -j (j>=1),
    4^-j at j>=0, times a static phase grid of 4^r equally spaced points
    on the unit circle at scale r. Use the maximum distance,
    distance in the shift being the maximum weight of a mismatched digit.
    At epsilon=4^-r, open orbit balls fix exactly the digits below and one
    phase. Their count is twice exp(h*n)*epsilon^(-5/2), h=log(2).
    """
    for n, r in product((0, 1, 2, 17, 100), (1, 2, 5, 23)):
        eps = Q(1, 4**r)
        digits = {i + j for i in range(n + 1) for j in range(-2*r-2, 2*r+3)
                  if Q(1, 2**(-j) if j < 0 else 4**j) >= eps}
        assert digits == set(range(-2*r, n+r+1))
        count = (2**len(digits)) * 4**r
        assert count**2 == 4 * (2**n)**2 / eps**5
    print("Two-scale symbolic model passed")


def gaussian():
    """Check the exponent identity before Gaussian integration and its limit."""
    from sympy import symbols, expand, cancel, diff, log, simplify
    alpha, y, m, s, v = symbols('alpha y m s v', positive=True)
    w = alpha*v - (alpha-1)*s
    left = -alpha*(y-m)**2/s + (alpha-1)*y**2/v
    right = -w/(v*s) * (y - alpha*v*m/w)**2 + alpha*(alpha-1)*m**2/w
    assert cancel(expand(left-right)) == 0
    moment = alpha*log(v) - (alpha-1)*log(s) - log(w) + alpha*(alpha-1)*(v-s)/w
    assert moment.subs(alpha, 1) == 0
    assert simplify(diff(moment, alpha).subs(alpha, 1) - log(v/s)) == 0
    print("Gaussian square completion and order-one limit passed")


if __name__ == "__main__":
    for t in (Q(0), Q(4, 5), Q(1)):
        adaptive_binary(t)
    for params in ((2, 2), (3, 2), (2, 3)):
        test_threshold(*params)
    for params in ((2, 8), (3, 5), (5, 4)):
        paired_perturbations(*params)
    for params in ((2, Q(4, 5)), (3, Q(1, 8)), (5, Q(1, 2))):
        posterior_evidence(*params)
    assert (1 + Q(4, 5)**4) / 2 == Q(881, 1250)
    two_scales()
    gaussian()
