"""Rebuild the deck group, spectral identities and dimension bound with Lean 4.24.0."""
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


MODULES = ("HolonomyGroup", "HolonomyReverse", "HolonomySpectra", "HolonomyDual", "HolonomyMinimal",)
THEOREMS = tuple("Holonomy." + name for name in (
    "Deck.commute", "Deck.twisted_zero", "Deck.match_column", "distinguish",
    "no_embedding", "no_isomorphism", "mask_bijective", "perm_bijective",
    "pair_sign", "pair_shift", "pair_weights", "sum_equal", "reversal_sum",
    "fixed_count", "fixed_equal", "triple_count", "primitive_equal", "subset_polynomial",
    "Binary.matched", "Binary.sign_sum", "Binary.projection", "Binary.dual_size",
    "Binary.double_dual", "Binary.dual_same", "Binary.dual_equivalent",
    "Binary.weight_preserves_op", "Binary.orthogonal", "Binary.extend", "Binary.small_code",
    "Binary.low_rank_or_corank", "Binary.dimension_bound",
    "Binary.code_linear", "Binary.uniform_fibres", "Binary.matrix_bound",
    "fiber_power", "b_zero", "label_exists", "sparse", "no_reverse_embedding",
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
            shutil.copyfile(HERE / name, Path(tmp) / name)
            subprocess.run(command + ["-o", module + ".olean", name], cwd=tmp, env=env, check=True)
        audit = Path(tmp) / "Audit.lean"
        code = [*("import " + m for m in MODULES), *("#print axioms " + n for n in THEOREMS)]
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
