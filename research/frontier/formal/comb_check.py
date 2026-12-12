"""Rebuild the comb proofs and audit their axioms with Lean 4.24.0."""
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
    "Comb", "CombAttraction", "CombDynamics", "CombGeometry",
    "CombUpper", "CombBranches", "CombEntropy", "CombCodes", "CombFamily",
    "CombEncoding", "CombSeparation", "CombValence", "CombRigidity",
    "CombVisits", "CombCycles", "CombCounts", "CombDendrite",
    "CombDistances", "CombScales", "CombTheorem",
)
THEOREMS = (
    "Comb.infinitely_many_junctions", "Comb.full_comb", "Comb.entropy",
    "Comb.scalar_entropy", "Comb.Code.image", "Comb.Code.same_observation",
    "Comb.Code.orbit_gap", "Comb.Code.core", "Comb.Code.exponential",
    "Comb.Code.exact_periodic", "Comb.Code.fixed_bijection", "Comb.Code.entropy",
    "Comb.Tree.mem", "Comb.Tree.branch_iff", "Comb.Tree.fourth_direction",
    "Comb.Tree.no_fifth", "Comb.Tree.rigid", "Comb.common_visits",
    "Comb.Tree.locally_connected", "Comb.Tree.separated", "Comb.Tree.no_loop",
    "Comb.Tree.dendrite", "Comb.Cycles.scalar_count", "Comb.Code.global_count",
    "Comb.Code.sharp", "Comb.Code.one_step", "Comb.Code.spectrum", "Comb.Code.sharp_limsup",
    "Comb.Tree.first_difference", "Comb.Tree.scale", "Comb.Tree.fibonacci_partition",
    "Comb.Tree.sharp_cover", "Comb.Tree.law", "Comb.Tree.embed_injective", "Comb.Tree.codes_uncountable",
    "Comb.Tree.arbitrary_precision", "Comb.Tree.continuum",
)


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
            shutil.copyfile(HERE / name, Path(tmp) / name)
            subprocess.run(command + ["-o", module + ".olean", name], cwd=tmp, env=env, check=True)
        audit = Path(tmp) / "Audit.lean"
        code = ["import CombTheorem", *("#print axioms " + n for n in THEOREMS)]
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
    print(f"Checked {len(MODULES)} comb modules and audited {len(checked)} axiom reports.")
