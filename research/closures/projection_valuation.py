"""Finite rational input inequalities for the all-iterate 2-adic proof."""
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "results"
X = [Q(t) for t in (.317, -.211, .419)]


def nu(t):
    if not t:
        return float("inf")
    n, d = Q(t).as_integer_ratio()
    assert d & (d-1) == 0
    return (n & -n).bit_length() - d.bit_length()


def hard_sites(record):
    sites = [[Q(float.fromhex(t)) for t in row] for row in record["point_hex"]]
    beta = Q(float.fromhex(record["beta_hex"]))
    assert 0 < beta < 1 and nu(beta) <= -50
    assert min(nu(t) for row in sites for t in row) >= -59
    d = [sum((x-t)**2 for x, t in zip(X, row)) for row in sites]
    assert len(set(d)) == len(d)
    picked = d.index(min(d))
    anchor = [x-2*t for x, t in zip(X, sites[picked])]
    assert list(map(nu, anchor)) == [-54, -55, -54]
    values = [nu(sum((x-y)*t for x, y, t in zip(a, b, anchor)))
              for a, b in combinations(sites, 2)]
    assert max(values) <= -100
    print("Finite sites", record["id"], "initial branch", picked, "largest valuation", max(values))


def circles(record, start):
    beta, r, angle, *center = map(Q, record["params"])
    assert 0 < beta < 1 and r > 0 and angle != 0 and nu(beta) <= -51
    x, y, z = map(nu, start)
    m = min(x, y)
    assert x != y and z > m and 0 > m
    assert nu(r) > m and min(map(nu, center)) > m
    print("Circles", record["id"], "horizontal minimum", m, "increment", nu(beta))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    source = ROOT / "raar-constellations/runs/raar-constellation-long01/report.json"
    cases = json.loads(source.read_text())["cases"]
    for case in (124, 611, 896, 1504, 1725, 1873):
        hard_sites(next(item for item in cases if item["id"] == case))
    source = ROOT / "raar-circles"
    for item in json.loads((source / "five-million/precision-cases.json").read_text())["cases"]:
        circles(item, X)
    for item in json.loads((source / "render/analysis.json").read_text())["runs"]:
        circles(item, item["start"])
