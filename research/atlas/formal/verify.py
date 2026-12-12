"""Generate and kernel-check exact hypotheses from the atlas, plus the abstract proof.

Usage: python research/atlas/formal/verify.py /path/to/mathlib4
A previously prepared Mathlib checkout is required. See docs/atlas-formal.md.
"""
import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import re
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
REGISTRY = HERE.parents[2] / "records/atlas.json"
MATHLIB = "f897ebcf72cd16f89ab4577d0c826cd14afaafc7"
THEOREMS = (
    "Chaos.Trap.attractor", "Chaos.Trap.maximal",
    "Chaos.Skew.exponential", "Chaos.Skew.decay", "Chaos.Skew.periodic_lift",
    "Chaos.Skew.dense_periodic", "Chaos.Skew.mixing", "Chaos.Skew.recurrent_visits",
    "Chaos.Skew.graph",
)
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def integer(n):
    if type(n) is not int:
        raise ValueError(f"Expected an integer, got {n!r}")
    return str(n) if n >= 0 else f"({n})"


def rational(s):
    if not isinstance(s, str):
        raise ValueError(f"Expected a rational string, got {s!r}")
    return f"({Fraction(s)})"


def instance(row):
    """Serialize only exact numbers into Lean, never untrusted source text."""
    family, p, b = row["family"], row["params"], row["bounds"]
    rate = row["rate"]
    if family == "solenoid":
        if rate != b["radius"]:
            raise ValueError("Inconsistent radius")
        values = [integer(p[k]) for k in "dpqbauclm"]
        values += [rational(b[k]) for k in ("radius", "wall", "separation")]
        # When m = 1 the gcd simplifies during normalization.
        proof = "norm_num [Premises.solenoid]"
        if p["m"] != 1:
            proof += "\n  decide +kernel"
    elif family == "graph":
        values = [integer(p[k]) for k in "tabdhcpre"]
        values += [rational(rate)] + [rational(b[k]) for k in ("wall", "roughness", "ripple")]
        proof = "norm_num [Premises.graph]"
    elif family == "lace":
        upper = Fraction(rate) * 1000
        if rate != b["rate_upper"] or upper.denominator != 1:
            raise ValueError("Inconsistent tent-map contraction")
        values = [integer(n) for n in (p["m"], b["branches"], upper.numerator)]
        digits = [f"({integer(x)},{integer(y)},{integer(z)})" for x, y, z in p["digits"]]
        values.append("[\n  " + ", ".join(digits) + "]")
        proof = "unfold Premises.lace\n  decide +kernel"
    else:
        raise ValueError(f"Unexpected family {family!r}")
    return f"Premises.{family} {' '.join(values)} := by\n  {proof}\n"


def alternates(registry):
    for part in registry["alternates"]:
        if not re.fullmatch(r"solenoid|graph|lace-[0-9]{2}-[01]", part):
            raise ValueError(f"Bad trial table name {part!r}")
        path = REGISTRY.parent / "atlas-trials" / (part + ".json")
        for r in json.loads(path.read_text(encoding="utf-8")):
            key, family = r["id"], r["family"]
            if not re.fullmatch(r"(?:solenoid|graph|lace)-[0-9]+-[0-9]+", key):
                raise ValueError(f"Bad trial id {key!r}")
            if family == "graph":
                r["rate"] = str(Fraction(r["params"]["r"], 100))
            elif family == "solenoid":
                r["rate"] = r["bounds"]["radius"]
            elif family == "lace":
                r["rate"] = r["bounds"]["rate_upper"]
                digits = r["params"]["hex"]
                if not re.fullmatch(r"(?:[0-9a-f]{3})+", digits):
                    raise ValueError(f"Bad digit string in {key}")
                r["params"]["digits"] = [[int(c, 16) for c in digits[i:i+3]]
                                         for i in range(0, len(digits), 3)]
            yield r


def generate(registry, include_trials=False):
    rows = list(registry["rows"])
    ids = {f"{family}-{n:02}" for family in ("solenoid", "graph", "lace") for n in range(1, 25)}
    if registry["schema"] != 1 or len(rows) != len(ids) or {r["id"] for r in rows} != ids:
        raise ValueError("Expected the complete atlas, once per case")
    if include_trials:
        rows.extend(alternates(registry))
        counts = {"solenoid": 384, "graph": 192, "lace": 1567}
        if registry["counts"] != counts or Counter(r["family"] for r in rows) != counts:
            raise ValueError("Unexpected coverage of trial tables")
        if len({r["id"] for r in rows}) != len(rows):
            raise ValueError("Duplicate case ID")
    code = [(HERE / "Attraction.lean").read_text(encoding="utf-8")]
    names = list(THEOREMS)
    for row in rows:
        key = row["id"]
        if row["family"] != key.split("-")[0]:
            raise ValueError(f"Mismatched family for {key}")
        name = "Cases." + key.replace("-", "_")
        code.append(f"theorem {name} : {instance(row)}")
        names.append(name)
    code.extend("#print axioms " + name for name in names)
    return "\n".join(code) + "\n", names


def check(mathlib, source, names):
    rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=mathlib, text=True).strip()
    if rev != MATHLIB:
        raise ValueError(f"Use Mathlib {MATHLIB}, found {rev}")
    run = subprocess.run(["lake", "env", "lean", "-DwarningAsError=true", str(source)],
                         cwd=mathlib, encoding="utf-8", stdout=subprocess.PIPE)
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    reports = re.findall(r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",
                         run.stdout)
    if {name for name, _ in reports} != set(names):
        raise ValueError(f"Missing axiom reports in {run.stdout}")
    for name, deps in reports:
        if deps and not set(deps.split(", ")) <= ALLOWED:
            raise ValueError(f"Unexpected axioms for {name}: {deps}")
    print(f"Lean passed {len(THEOREMS)} general results and {len(names)-len(THEOREMS)} "
          "case premise checks. Only standard axioms used.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mathlib", type=Path, help="Local Mathlib v4.24.0 checkout")
    parser.add_argument("--all", action="store_true", help="Include every additional design trial")
    parser.add_argument("--emit", type=Path, help="Keep a copy of the exact checked source")
    args = parser.parse_args()
    code, names = generate(json.loads(REGISTRY.read_text(encoding="utf-8")), args.all)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "Atlas.lean"
        path.write_text(code, encoding="utf-8")
        check(args.mathlib, path, names)
    if args.emit:
        args.emit.write_text(code, encoding="utf-8")


if __name__ == "__main__":
    main()
