"""Exclude constant nearest-site itineraries for six finite-point RAAR maps."""
from pathlib import Path
import json

import mpmath as mp

ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "results/raar-constellations/runs/raar-constellation-long01/report.json"
CASES = (124, 611, 896, 1504, 1725, 1873)
iv = mp.iv
iv.dps = 80


def exact(value):
    n, d = float.fromhex(value).as_integer_ratio()
    return iv.mpf(n)/d


def norm(v):
    return iv.sqrt(sum(x**2 for x in v))


def check(raw):
    beta = exact(raw["beta_hex"])
    sites = [[exact(x) for x in row] for row in raw["point_hex"]]
    assert 0 < beta < 1 and len(sites) > 1
    assert all(norm(p[:2]) > 0 for p in sites)
    seen = []
    for j, p in enumerate(sites):
        b = p[:2]
        B = norm(b)
        R = (B-beta)/(1-beta)
        z = (1-2*beta)/(1-beta)*p[2]
        if R > B+beta:
            center = [(2-R/B)*x for x in b]
            radius = iv.mpf(0)
            method = "limit"
        else:
            assert R < B+beta and B+beta < 2
            center, radius, method = b, beta, "disk"

        def gap(q):
            # Competitor squared distance minus selected squared distance at the center.
            return sum((x-u)**2 - (x-v)**2 for x, u, v in zip(center+[z], q, p))

        def direction(q):
            return [x-y for x, y in zip(q, b)]

        if any(gap(q)+2*radius*norm(direction(q)) < 0 for q in sites):
            seen.append(method)
            continue

        assert raw["id"] == 611 and j == 7 and method == "disk"
        q = sites[1]
        distance = norm(direction(q))
        unit = [x/distance for x in direction(q)]
        assert gap(q)/(2*distance) < -iv.mpf(".65")
        assert sum(u*v for u, v in zip(b, unit)) < -iv.mpf(".8")
        assert iv.mpf(".94") < beta < iv.mpf(".942")
        assert iv.mpf(".93") < B < iv.mpf(".931") < beta
        seen.append("expansion")
    print("Case", raw["id"], {m: seen.count(m) for m in sorted(set(seen))})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    for case in CASES:
        check(next(item for item in json.loads(REPORT.read_text())["cases"] if item["id"] == case))
