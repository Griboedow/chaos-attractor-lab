"""Continuous tent skew products. Certificate arithmetic is integral."""
from collections import Counter
from functools import lru_cache
from heapq import heappop, heappush
from itertools import product
from random import Random

# Centered grid radius, tree trial, cycle trial, section names.
PAIRS = (
    (4, 137, 526, "Split frame", "Box kite"),
    (3, 73, 213, "Broken crown", "Ice crystal"),
    (5, 404, 134, "Hinged window", "Rising steps"),
    (3, 483, 205, "Coral shelf", "Embroidered ring"),
    (4, 226, 349, "Forked lightning", "Trident"),
    (5, 4, 221, "Six hooks", "Crossed pennants"),
    (5, 513, 183, "Tuning forks", "Stacked bows"),
    (6, 349, 109, "Double gate", "Staircase"),
    (6, 155, 493, "Open lantern", "Bat wings"),
    (7, 23, 238, "Side door", "Double triangle"),
    (7, 384, 407, "Three vanes", "Six elbows"),
    (7, 288, 36, "Torn envelope", "Braided trident"),
)
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1))
ACTIONS = ((1, 2, 3), (-1, -2, -3), (2, 3, 1),
           (-2, -3, -1), (2, -1, 3), (2, -1, -3))
BURN = 32


def terminals(r):
    return [tuple(r * x for x in d) for d in AXES]


def neighbors(p):
    x, y, z = p
    return ((x-1, y, z), (x+1, y, z), (x, y-1, z),
            (x, y+1, z), (x, y, z-1), (x, y, z+1))


@lru_cache(None)
def lattice(r):
    nodes = set(product(range(1-r, r), repeat=3))
    nodes.update(terminals(r))
    return {p: [q for q in neighbors(p) if q in nodes] for p in sorted(nodes)}


def orbit(p, action):
    q = p
    while True:
        yield q
        q = tuple(q[j-1] if j > 0 else -q[-j-1] for j in action)
        if q == p:
            return


def candidate(r, trial):
    """Join six terminals by weighted shortest paths and close under a symmetry."""
    rng = Random((r << 32) + trial)
    action = rng.choice(ACTIONS)
    grid = lattice(r)
    arms = terminals(r)
    rng.shuffle(arms)
    occupied = {(0, 0, 0)} if action != ACTIONS[0] or rng.randrange(2) else {arms.pop()}
    radial = rng.choice((0, 1, 1, 2, 3))
    noise = rng.choice((1, 4, 10, 20, 600))
    target = rng.randrange(1, r)
    cost = {p: rng.randrange(noise)+1+radial*(max(map(abs, p))-target)**2 for p in grid}
    for arm in arms:
        if arm in occupied:
            continue
        queue = [(0, arm, None)]
        prev = {}
        while queue:
            length, p, before = heappop(queue)
            if p in prev:
                continue
            prev[p] = before
            if not occupied.isdisjoint(grid[p]):
                while p is not None:
                    occupied.update(orbit(p, action))
                    p = prev[p]
                break
            for q in grid[p]:
                if q not in prev:
                    heappush(queue, (length+cost[q], q, p))
    return dict(m=2*r+1, digits=[[x+r for x in p] for p in sorted(occupied)])


def floor_index(test, upper):
    """Largest integer in [0, upper) satisfying a decreasing predicate."""
    low = 0
    while upper - low > 1:
        mid = (low+upper)//2
        if test(mid):
            low = mid
        else:
            upper = mid
    return low


def certificate(params):
    """Prove the six boundary contacts and count edges before passing to the limit."""
    if set(params) != {"m", "digits"}:
        raise ValueError("unexpected parameter keys")
    m, digits = params["m"], params["digits"]
    if type(m) is not int or m < 3 or m % 2 == 0:
        raise ValueError("odd mesh required")
    r, k = m//2, len(digits)
    if any(len(p) != 3 or any(type(x) is not int or not 0 <= x < m for x in p)
           for p in digits):
        raise ValueError("invalid subcube")
    nodes = {tuple(x-r for x in p) for p in digits}
    if len(nodes) != k or {p for p in nodes if max(map(abs, p)) == r} != set(terminals(r)):
        raise ValueError("need distinct cubes with exactly six axial boundary cubes")
    stack = [min(nodes)]
    seen = set()
    twice = 0
    while stack:
        p = stack.pop()
        if p in seen:
            continue
        seen.add(p)
        for q in neighbors(p):
            if q in nodes:
                twice += 1
                if q not in seen:
                    stack.append(q)
    if seen != nodes:
        raise ValueError("disconnected contact graph")
    upper = 1 + floor_index(lambda j: (m*j)**4 <= k * 1000**4, 1000)
    if upper >= 1000 or (m*upper)**4 <= k * 1000**4:
        raise ValueError("contraction failed")
    power = k**1000
    lower = floor_index(lambda j: m**j <= power, 3000)
    if not m**lower <= power < m**(lower+1):
        raise ValueError("dimension failed")
    return dict(branches=k, edges=twice//2, cycles=twice//2-k+1,
                rate_upper=f"{upper}/1000", dimension=f"1 + log({k})/log({m})",
                dimension_milli_floor=1000+lower)


def records():
    rows = []
    for r, tree, cycle, left, right in PAIRS:
        for trial, name in [(tree, left), (cycle, right)]:
            p = candidate(r, trial)
            bounds = certificate(p)
            conclusion = ("Its second homology has infinite rank." if bounds["cycles"] else
                          "The whole attractor is contractible.")
            rows.append(dict(
                id=f"lace-{len(rows)+1:02d}", name=name, family="lace", trial=trial,
                params=p, bounds=bounds, entropy=f"log {bounds['branches']}",
                rate=bounds["rate_upper"],
                theorem=f"Mixing suspension with Hausdorff dimension {bounds['dimension']}. "
                        f"{conclusion} The plot shows the central section."
            ))
    return rows


def close_pair(m):
    """Two maps whose common-start trajectories stay within 1/(m-1) forever."""
    if type(m) is not int or m < 7 or m % 2 == 0:
        raise ValueError("use an odd mesh of at least seven")
    r = m//2
    axes = [(0, 0, 0)] + [p for i in range(1, r+1) for p in terminals(i)]
    pair = []
    for j, last in enumerate(((2, 1, 0), (1, 1, 0))):
        p = dict(m=m, digits=[[x+r for x in point] for point in axes+[last]])
        b = certificate(p)
        if b["branches"] != 3*m-1 or b["cycles"] != j:
            raise ValueError("unexpected one-cube topology")
        pair.append(p)
    return pair


def second_rank(params):
    """Independent check via the exact face centers of second-level copies."""
    m, digits = params["m"], params["digits"]
    # Numerators over 2 m^2. Two equal centers mean one contact.
    counts = Counter()
    for (x, y, z), (u, v, w) in product(digits, repeat=2):
        a, b, c = 2*(m*x+u)+1, 2*(m*y+v)+1, 2*(m*z+w)+1
        counts.update(neighbors((a, b, c)))
    if max(counts.values()) > 2:
        raise ValueError("triple intersection")
    return sum(t == 2 for t in counts.values()) - len(digits)**2 + 1


def addresses(k, n):
    """LCG digit stream, including warmup. No floating point arithmetic."""
    seed = 0x9e3779b9
    for _ in range(n+BURN):
        seed = (1664525 * seed + 1013904223) % 2**32
        yield seed*k >> 32


@lru_cache(None)
def coverage(k):
    """Length of a retained prefix containing every ordered pair of digits."""
    missing = k*k
    seen = bytearray(missing)
    for j, index in enumerate(addresses(k, 400_000), -BURN):
        # Require both symbols of a pair to be among retained iterations.
        if j > 0:
            pair = index*k+previous
            if not seen[pair]:
                seen[pair] = 1
                missing -= 1
                if missing == 0:
                    return j+1
        previous = index
    raise ValueError(f"{missing} missing ordered pairs with {k} branches")


def verify(rows):
    rows = list(rows)
    if len(rows) != 2 * len(PAIRS):
        raise ValueError("incomplete pair list")
    distinct = set()
    for i, (row, expected) in enumerate(zip(rows, records(), strict=True)):
        b = certificate(row["params"])
        if b != row["bounds"] or any(row[key] != v for key, v in expected.items()):
            raise ValueError(f"record mismatch in {expected['id']}")
        if (b["cycles"] > 0) != bool(i % 2):
            raise ValueError("incorrect topology")
        if second_rank(row["params"]) != (b["branches"]+1)*b["cycles"]:
            raise ValueError("second-level contact recurrence failed")
        if coverage(b["branches"]) > 120_000:
            raise ValueError("selected sample misses a level-two address")
        if i % 2 == 0:
            distinct.add(b["dimension_milli_floor"])
        elif b["dimension"] != rows[i-1]["bounds"]["dimension"]:
            raise ValueError("unmatched dimension or entropy")
    if len(distinct) != len(PAIRS):
        raise ValueError("different pairs need disjoint dimension intervals")
    for m in (7, 9, 15, 101):
        close_pair(m)
    return True


def points(row, n):
    """Address samples of the exact central section, not physical iterates."""
    import numpy as np
    p = row["params"]
    certificate(p)
    m, digits = p["m"], p["digits"]
    x = y = z = 0.0
    result = np.empty((n, 3))
    for j, index in enumerate(addresses(len(digits), n), -BURN):
        a, b, c = digits[index]
        x, y, z = (x+a)/m, (y+b)/m, (z+c)/m
        if j >= 0:
            result[j] = x, y, z
    return result


def search():
    # Match the mesh and alphabet size. Count each pair of trial IDs once.
    count = 0
    unique = {}
    for r in range(3, 8):
        frequencies = {}
        for trial in range(600):
            p = candidate(r, trial)
            b = certificate(p)
            key = p["m"], tuple(map(tuple, p["digits"]))
            unique[key] = coverage(b["branches"])
            counts = frequencies.setdefault(b["branches"], [0, 0])
            counts[int(b["cycles"] > 0)] += 1
        matches = sum(a*b for a, b in frequencies.values())
        print(2*r+1, "mesh,", matches, "matched trial pairs")
        count += matches
    print("3000 trials,", count, "matched pairs before geometric selection")
    print(len(unique), "distinct lists,", max(unique.values()), "samples suffice for all")
    if max(unique.values()) > 190_000:
        raise ValueError("coverage bound for the full search failed")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search", action="store_true")
    if parser.parse_args().search:
        search()
    batch = records()
    verify(batch)
    print("id mesh trial vertices edges cycle-rank upper-rate floor(1000D) coverage")
    for row in batch:
        b = row["bounds"]
        print(row["id"], row["params"]["m"], row["trial"], b["branches"],
              b["edges"], b["cycles"], row["rate"], b["dimension_milli_floor"],
              coverage(b["branches"]))
