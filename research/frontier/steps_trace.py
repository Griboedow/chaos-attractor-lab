"""Certified finite singular growth for the positive Sinkhorn portrait starts.

Run with Python 3.12 and python-flint 0.9.0. All decisive comparisons use
Arb intervals or integers. See docs/frontier-steps-positive.md.
"""

import sys
from itertools import combinations
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Mat
from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.closures.steps_sinkhorn import Iteration, dyadic, require
from research.frontier.steps_graph import abmat, bound, box, delta, ident, norm
from research.frontier.steps_positive import RADIUS, anchors, archive, phase

# Initial phase, close passes (time, vertex, index), inverse distance bound.
PASSES = {
    150: (0, [(5013, "A", 3), (4817, "B", 24)], 1000),
    987: (3, [(685, "A", 0), (303, "B", 50)], 300),
}
# Number of overlapping windows with just one expanding singular value.
COUNTS = {
    150: {256: 1854, 512: 1568, 1024: 1101, 2048: 0, 4096: 0, 8192: 0},
    987: {256: 603, 512: 238, 1024: 3, 2048: 0, 4096: 0, 8192: 0},
}
# Lower endpoints in units of 10^-8 for the 8192-step log rates.
RATES = {
    150: (990403, 356668, -4599392),
    987: (2093706, 1057486, -9726720),
}


def frame(matrix):
    """Propose a dyadic frame by orthogonalization. Only invertibility matters."""
    rows = []
    for v in matrix.transpose().tolist():
        for u in rows:
            dot = sum(x * y for x, y in zip(v, u, strict=True))
            v = [(x - dot * y).mid() for x, y in zip(v, u, strict=True)]
        length = sum(x * x for x in v).sqrt()
        rows.append([(x / length).mid() for x in v])
    return Mat(rows).transpose()


def enclose(m, start, n, inspect):
    """Enclose the states and derivatives in moving coordinates."""
    p = [x.mid() for x in start]
    error = bound(abmat(delta(start, p)))
    bases = [ident(3)]
    inverses = [ident(3)]
    maps = []
    for t in range(n):
        S = bases[-1]
        radius = norm(abmat(S) * error)
        domain = box(p, radius)
        inspect(t, domain, radius)
        f, J = m.step(p)
        _, X = m.step(domain)
        R = frame((J * S).mid())
        inv = R.inv()
        q = [u.mid() for u in f]
        M = inv * X * S
        error = bound(abmat(M) * error + abmat(inv * delta(f, q)))
        p = q
        bases.append(R)
        inverses.append(inv)
        maps.append(M)
    inspect(n, box(p, norm(abmat(bases[-1]) * error)), norm(abmat(bases[-1]) * error))
    return maps, bases, inverses


def windows(maps, bases, inverses, first):
    """Enclose the derivative over every window of each dyadic length."""
    n = len(maps)
    length = 1
    while length < n:
        maps = [right * left for right, left in zip(maps[length:], maps)]
        length *= 2
        if length >= first:
            yield (
                length,
                (bases[i + length] * T * inverses[i] for i, T in enumerate(maps)),
            )


def coefficients(T):
    """First two elementary symmetric functions of squared singular values."""
    B = sum(x * x for x in T.entries())
    C = sum(
        (T[i, a] * T[j, b] - T[i, b] * T[j, a]) ** 2
        for i, j in combinations(range(3), 2)
        for a, b in combinations(range(3), 2)
    )
    return B, C


def log_rates(B, C, D, length, lower):
    """Enclose the three singular values from separated symmetric sums."""
    major = B - 2 * C.sqrt()
    pair = C - 6 * B * D / C
    require(major > 0 and pair > 0 and D > 0, "spectral separation")
    lo = [major, pair / B, D / C]
    hi = [B, C / major, D / pair]
    for x, y, j in zip(lo, hi, lower, strict=True):
        require(x.log() * 10**8 > j * (2 * length), "rate lower bound")
        require(y.log() * 10**8 < (j + 1) * (2 * length), "rate upper bound")


def verify(no):
    row = archive(no)
    base = anchors(no, row)
    ctx.prec = 768
    m = Iteration(row)
    start = list(map(dyadic, row["starting_state"]))
    phase0, passes, scale = PASSES[no]
    n = 8192

    def inspect(t, state, radius):
        require(radius < A(2) ** -460, "state radius")
        phase(no, phase0 + t, state)
        for time, k, i in passes:
            if time == t:
                require(
                    norm(delta(state, box(base[k][i], RADIUS))) * scale < 1,
                    "close pass",
                )

    require(all(0 <= t <= n for t, _, _ in passes), "pass times")
    data = enclose(m, start, n, inspect)
    counts = {}
    for length, matrices in windows(*data, first=256):
        D = (m.a * m.a * m.b) ** (2 * length)
        require(0 < D < 1, "volume")
        single = []
        for i, T in enumerate(matrices):
            B, C = coefficients(T)
            sign = 1 - B + C - D
            require(sign < 0 or (sign > 0 and B > 3), ("unit threshold", length, i))
            if sign < 0:
                single.append(i)
            if length == n:
                log_rates(B, C, D, n, RATES[no])
        require(i + 1 == n - length + 1, "window coverage")
        counts[length] = len(single)
        print(
            "Case",
            no,
            "length",
            length,
            "single expansion",
            len(single),
            "of",
            i + 1,
            flush=True,
        )
    require(counts == COUNTS[no], "window counts")


if __name__ == "__main__":
    for number in COUNTS:
        verify(number)
