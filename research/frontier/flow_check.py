"""Rebuild the linked-section Lean proofs with the pinned atlas dependencies."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from flow_knots import DEGREES, DESIGNS, certificate

HERE = Path(__file__).resolve().parent
ATLAS = HERE.parent / "atlas" / "formal"
sys.path.insert(0, str(ATLAS))
import verify


def applications():
    lines = ["import flow_knots", "open FrontierKnots", "open Set"]
    names = []
    for case, spec in DESIGNS.items():
        certificate(spec)
        for i, d in enumerate(DEGREES[:spec.n]):
            m, t = spec.offsets[i], spec.twists[i]
            b = pow(m, -1, d)
            a = (1-m*b)//d
            name = f"FlowCase.case_{case}_basin_{i+1}"
            names.append(name)
            lines.extend([
                f"theorem {name} :",
                f"    Atlas.Result (Atlas.Solenoid.base {d}) (spatial {d} ({m}) ({t}))",
                f"      (fun _ => 0) 1 (rate {d}) ∧",
                f"    InjOn (spatial {d} ({m}) ({t})) tube := by",
                "  exact ⟨section_result (by decide) _ _,",
                f"         section_injective (α:=({a})) (β:=({b})) (by decide) (by decide)⟩",
                f"#print axioms {name}",
            ])
    return "\n".join(lines)+"\n", names


def check(mathlib):
    ref = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=mathlib, text=True).strip()
    if ref != verify.MATHLIB:
        raise ValueError(f"Expected Mathlib {verify.MATHLIB}, got {ref}")
    cfg = subprocess.check_output([
        "lake", "env", sys.executable, "-c",
        "import json,os,shutil; print(json.dumps([shutil.which('lean'),os.environ['LEAN_PATH']]))"
    ], cwd=mathlib, text=True)
    lean, path = json.loads(cfg)
    source, cases = applications()
    with tempfile.TemporaryDirectory() as work:
        env = dict(os.environ, LEAN_PATH=work+os.pathsep+path)
        for module in ("Attraction", "Models", "ModelDynamics", "ModelEntropy",
                       "flow_knots", "Applications"):
            dst = Path(work)/(module+".lean")
            if module == "Applications":
                dst.write_text(source)
            else:
                folder = HERE if module == "flow_knots" else ATLAS
                shutil.copyfile(folder/dst.name, dst)
            run = subprocess.run([lean, "-DwarningAsError=true", "-o", module+".olean", dst.name],
                                 cwd=work, env=env, text=True, stdout=subprocess.PIPE)
            if run.returncode:
                print(run.stdout)
                run.check_returncode()
            if module == "flow_knots":
                verify.audit(run.stdout, ["FrontierKnots."+name for name in
                                          ("section_result", "extended_result", "section_injective")])
            if module == "Applications":
                verify.audit(run.stdout, cases)
            print("Checked", module, flush=True)
    print(f"Checked {len(cases)} model-coordinate section updates and the conditional memory theorem.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mathlib", type=Path)
    check(parser.parse_args().mathlib)
