"""Rebuild the polynomial window theorem with Lean 4.24.0."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "atlas/formal"))
import verify


MODULES = (
    "Attraction", "CyclicCore", "CyclicCrossings", "CyclicWords", "CyclicEntropy",
    "CyclicShift", "PolynomialBranch", "PolynomialGap", "PolynomialItinerary",
    "PolynomialWindow", "PolynomialRobust", "PolynomialTransfer", "PolynomialHenon",
    "PolynomialSimultaneous", "PolynomialHermite",
)
THEOREMS = tuple("PolynomialWindow." + name for name in (
    "G_difference", "root_exists", "root", "D_bound", "D_cont", "S_difference",
    "gap_cont", "gap_identity", "gap_end", "first", "G_return", "critical_value",
    "critical_endpoint", "strict_lower", "itinerary", "enlarge", "trap",
    "crossing_at_seam", "strict_crossing", "windows", "tube", "Window.strict_faces",
    "Window.robust", "Window.certified", "LocalData.coordinates", "LocalData.at_zero",
    "LocalData.localize", "LocalData.transfer", "Family.same_map", "Family.separate",
    "Family.simultaneous", "Hermite.expand", "Hermite.factor", "Hermite.interpolation",
    "Hermite.universal",
))


def check(mathlib):
    rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=mathlib, text=True).strip()
    if rev != verify.MATHLIB:
        raise ValueError(f"Use Mathlib {verify.MATHLIB}, found {rev}")
    cfg = subprocess.check_output(
        ["lake", "env", sys.executable, "-c",
         "import json, os, shutil; print(json.dumps([shutil.which('lean'), os.environ['LEAN_PATH']]))"],
        cwd=mathlib, encoding="utf-8")
    lean, lean_path = json.loads(cfg)
    command = [lean, "-DwarningAsError=true"]
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ, LEAN_PATH=tmp + os.pathsep + lean_path)
        for module in MODULES:
            print(f"Checking {module}", flush=True)
            name = module + ".lean"
            source = verify.HERE if module == "Attraction" else HERE
            shutil.copyfile(source / name, Path(tmp) / name)
            subprocess.run(command + ["-o", module + ".olean", name], cwd=tmp, env=env, check=True)
        audit = Path(tmp) / "Audit.lean"
        code = ["import PolynomialHermite", *("#print axioms " + n for n in THEOREMS)]
        audit.write_text("\n".join(code) + "\n", encoding="utf-8")
        result = subprocess.run(command + [audit.name], cwd=tmp, env=env, encoding="utf-8",
                                stdout=subprocess.PIPE)
        print(result.stdout, end="")
        result.check_returncode()
        return verify.audit(result.stdout, THEOREMS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mathlib", type=Path, help="Prepared Mathlib v4.24.0 checkout")
    checked = check(parser.parse_args().mathlib.resolve())
    print(f"Checked {len(MODULES)} modules and audited {len(checked)} axiom reports.")
