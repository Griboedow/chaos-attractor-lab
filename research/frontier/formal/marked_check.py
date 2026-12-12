"""Rebuild the sheet conjugacy threshold and integral lattice obstruction with Lean 4.24.0."""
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


MODULES = ("Marked", "MarkedNorm", "MarkedIntegral", "MarkedCover",)
THEOREMS = tuple("Marked." + name for name in (
    "annihilator", "correction", "intertwines", "simultaneous",
    "common_fixed", "basis_detects", "no_conjugacy", "fixedEnumeration", "all_words",
    "Lattice.norm_formula", "Lattice.norm_invariant", "Lattice.norm_image",
    "Lattice.full_stabilizer", "Lattice.proper_stabilizer", "Lattice.top_norm",
    "Lattice.tag_surjective", "Lattice.tag_eq", "Lattice.map_norm", "Lattice.fixed_invariant",
    "fixed_sheet", "fixed_extra", "fixed_left", "fixed_right", "integral_obstruction",
    "Cover.block_add", "Cover.decode_encode", "Cover.encode_decode",
    "Cover.residue_card", "Cover.exact_representatives", "Cover.equivariant",
    "Cover.block_injective", "Cover.coset_criterion", "Cover.signed_even",
    "Cover.product_divisor", "Cover.degree_divisor", "Cover.four_paired", "Cover.covering_divisor",
    "Cover.turn_inverse", "Cover.transpose_relation", "Cover.transpose_identity",
    "Cover.transpose_coordinates", "Cover.many_blocks", "Cover.many_residues",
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
