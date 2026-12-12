"""Reproduce the unconditional short-period exclusions. Requires GNU C++20."""
import json
import struct
import subprocess
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "results/raar-constellations/runs/raar-constellation-long01/report.json"
LIMITS = {124: 6, 611: 6, 896: 9, 1504: 8, 1725: 6, 1873: 7}


def bits(value):
    return struct.unpack(">Q", struct.pack(">d", float.fromhex(value)))[0]


def verify():
    cases = {item["id"]: item for item in json.loads(REPORT.read_text())["cases"]}
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work)/"periods"
        subprocess.run(["g++", "-std=c++20", "-O3", "-ffp-contract=off",
                        str(Path(__file__).with_suffix(".cpp")), "-o", str(binary)], check=True)
        for number, limit in LIMITS.items():
            case = cases[number]
            sites = case["point_hex"]
            params = [bits(case["beta_hex"]), *(bits(t) for row in sites for t in row)]
            data = " ".join(map(str, (number, len(sites), limit, *params)))
            result = subprocess.run([str(binary)], input=data, text=True,
                                    stdout=subprocess.PIPE, check=True)
            rows = result.stdout.splitlines()
            if len(rows) != limit-1:
                raise ArithmeticError(result.stdout)
            for p, row in enumerate(rows, start=2):
                if not row.startswith(f"Case {number} period {p} left 0 of "):
                    raise ArithmeticError(row)
            print(f"Case {number}: excluded periods 2 to {limit}", flush=True)


if __name__ == "__main__":
    verify()
