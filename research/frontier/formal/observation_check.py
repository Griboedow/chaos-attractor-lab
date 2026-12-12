"""Audit the finite-input observation theorem against the pinned Mathlib."""
import argparse
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "atlas/formal"))
import verify


MODULES = ("ObservationGrid", "ObservationAvoid", "ObservationTrace",
           "ObservationCoincidence", "ObservationTube")
THEOREMS = tuple("Observation." + name for name in (
    "binary_grid", "formula", "reset", "sharp", "finite_binary64",
    "dyadic_dense", "escape", "select",
    "Family.regular", "Family.normalized", "Family.identical",
    "Family.zero_start", "Family.finite_experiments", "Family.machine",
    "height_positive", "iterates", "observation", "Levels.all_starts",
))


def combined_source():
    """Inline local imports in dependency order, preserving section boundaries."""
    imports, body = set(), []
    for index, name in enumerate(MODULES):
        for line in (HERE / (name + ".lean")).read_text(encoding="utf-8").splitlines():
            if line.startswith("import Mathlib."):
                imports.add(line)
            elif line.startswith("import "):
                if line.removeprefix("import ") not in MODULES[:index]:
                    raise ValueError(f"Unresolved local dependency in {name}: {line}")
            else:
                body.append(line)
        body.append("end")
    return "\n".join([*sorted(imports), *body,
                      *("#print axioms " + n for n in THEOREMS)]) + "\n"


def check(mathlib):
    with tempfile.TemporaryDirectory() as tmp:
        bundle = Path(tmp) / "ObservationAudit.lean"
        bundle.write_text(combined_source(), encoding="utf-8")
        return verify.check(mathlib, bundle, THEOREMS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mathlib", type=Path, help="Prepared Mathlib v4.24.0 checkout")
    checked = check(parser.parse_args().mathlib.resolve())
    print(f"Checked {len(MODULES)} observation sources and audited {len(checked)} axiom reports.")
