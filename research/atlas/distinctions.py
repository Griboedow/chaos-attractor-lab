"""Separate geometric and dynamical types by provable invariants."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def log_unit(x):
    """Enclose ln(x) for rational 1 <= x <= 2 by 12 positive terms."""
    if not 1 <= x <= 2:
        raise ValueError("range reduction")
    y = (x-1)/(x+1)
    lo = 2*sum(y**i / i for i in range(1, 25, 2))
    return lo, lo + 2*y**25 / (25*(1-y*y))


@lru_cache(None)
def log_bounds(x):
    if x <= 1:
        raise ValueError("positive logarithm required")
    x = Q(x)
    n = 0
    while x > 2:
        x /= 2
        n += 1
    return tuple(a+n*b for a, b in zip(log_unit(x), log_unit(Q(2))))


def graph_dim(t, r):
    scale = 10**14
    u = isqrt((t*t-4)*scale**2)
    a = log_bounds((t+Q(u, scale))/2)[0]
    b = log_bounds((t+Q(u+1, scale))/2)[1]
    c, d = log_bounds(Q(100, r))
    return 3-d/a, 3-c/b


def lace_dim(m, k):
    a, b = log_bounds(m)
    c, d = log_bounds(k)
    return 1+c/b, 1+d/a


def prove_disjoint(intervals):
    spans = sorted(intervals)
    if not all(lo <= hi for lo, hi in spans):
        raise ValueError("invalid enclosure")
    if any(left[1] >= right[0] for left, right in zip(spans, spans[1:])):
        raise ValueError("overlapping dimensions")


def classify(rows):
    by_type = {}
    groups = defaultdict(list)
    dynamics = set()
    for row in rows:
        p, b, family = row["params"], row["bounds"], row["family"]
        if family == "graph":
            signature = family, p["t"], p["r"]
            dynamics.add((family, p["t"]))
        elif family == "lace":
            signature = family, b["cycles"] > 0, p["m"], b["branches"]
            dynamics.add((family, b["branches"], b["cycles"] > 0))
        elif family == "solenoid":
            d = p["d"]
            if d < 2 or any(d % (j*j) == 0 for j in range(2, isqrt(d)+1)):
                raise ValueError("only squarefree degrees may be counted directly")
            signature = (family, d)
            dynamics.add(signature)
        else:
            raise ValueError(family)
        by_type.setdefault(signature, row["id"])
    for family, *args in by_type:
        if family == "graph":
            groups["graph"].append(graph_dim(*args))
        elif family == "lace":
            groups["cycle" if args[0] else "tree"].append(lace_dim(*args[1:]))
    for spans in groups.values():
        prove_disjoint(spans)
    return len(dynamics), list(by_type.values())


def verify():
    data = json.loads((ROOT/"records/atlas.json").read_text(encoding="utf-8"))
    rows = data["rows"]
    n, reps = classify(rows)
    if len(reps) != n or n != 72:
        raise ValueError("selected cases no longer separated")
    all_rows = rows.copy()
    for part in data["alternates"]:
        all_rows.extend(json.loads((ROOT/f"records/atlas-trials/{part}.json").read_text(encoding="utf-8")))
    n, reps = classify(all_rows)
    if n != 201 or len(reps) != 471:
        raise ValueError("count changed")
    print("Selected: 72 pairwise nonconjugate systems on 72 bi-Lipschitz inequivalent sets.")
    print("Full search: at least", n, "conjugacy classes and", len(reps), "bi-Lipschitz classes.")
    return reps


if __name__ == "__main__":
    verify()
