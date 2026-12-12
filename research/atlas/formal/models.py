"""Check attraction, mixing, density of periodic points and positive entropy using Lean 4.24.0 and a pinned Mathlib checkout."""
import argparse
from fractions import Fraction
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

if __package__:
    from . import verify
else:
    import verify


GENERAL = (*verify.THEOREMS, "Atlas.certify", "Atlas.Torus.bijective",
           "Atlas.Torus.attracts", "Atlas.Solenoid.attracts", "Atlas.Lace.ratio_eq",
           "Atlas.Lace.attracts", "Atlas.graph", "Atlas.solenoid", "Atlas.lace",
           "Atlas.Entropy.graph", "Atlas.Entropy.solenoid", "Atlas.Entropy.lace")


def application(row):
    """State the resulting attraction theorem with the complete parameter tuple."""
    key = row["id"].replace("-", "_")
    family = row["family"]
    p = row["params"]

    def args(keys):
        return " ".join(verify.integer(p[x]) for x in keys)

    cert = "Cases." + key
    name = "AttractionCases." + key
    if family == "graph":
        q = verify.rational(row["rate"])
        goal = (f"(Torus.base {args('t')}) (Torus.update {args('tabdhcpref')}) "
                f"(Torus.center {args('abdhcpef')}) ((({args('e')}:ℤ):ℝ)/100 + 1/20) ({q}:ℚ)")
        proof = f"Atlas.Entropy.graph {cert} {args('f')}"
    elif family == "solenoid":
        q = verify.rational(row["rate"])
        goal = (f"(Solenoid.base {args('d')}) (Solenoid.update {args('dbauclmhkvfj')}) "
                f"(fun _ => 0) 1 ({q}:ℚ)")
        proof = f"Atlas.Entropy.solenoid {cert} {args('hkvfj')}"
    elif family == "lace":
        m = args("m")
        k = verify.integer(row["bounds"]["branches"])
        u = verify.integer((Fraction(row["rate"]) * 1000).numerator)
        digits = ", ".join(f"({verify.integer(x)},{verify.integer(y)},{verify.integer(z)})"
                           for x, y, z in p["digits"])
        goal = (f"(Lace.base {k} (by decide)) "
                f"(Lace.update {k} (by decide) {m} [{digits}]) (fun _ => 0) 2 ({u}/1000)")
        proof = f"Atlas.Entropy.lace {cert}"
    else:
        raise ValueError(f"Unknown family {family!r}")
    return name, f"theorem {name} : Result {goal} := {proof}\n"


def declarations(registry, include_trials=False):
    _, premises = verify.declarations(registry, include_trials)
    rows = list(registry["rows"])
    if include_trials:
        rows.extend(verify.alternates(registry))
    pairs = []
    for row, (name, premise) in zip(rows, premises, strict=True):
        if name != "Cases." + row["id"].replace("-", "_"):
            raise ValueError("Mismatched premise")
        target, theorem = application(row)
        pairs.append((target, premise + theorem))
    return pairs


def check(mathlib, pairs, batch_size, emit):
    rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=mathlib, text=True).strip()
    if rev != verify.MATHLIB:
        raise ValueError(f"Use Mathlib {verify.MATHLIB}, found {rev}")
    # Rebuild all local modules in a clean temporary directory.
    cfg = subprocess.check_output(
        ["lake", "env", sys.executable, "-c",
         "import json, os, shutil; print(json.dumps([shutil.which('lean'), os.environ['LEAN_PATH']]))"],
        cwd=mathlib, encoding="utf-8")
    lean, lean_path = json.loads(cfg)
    head = "import ModelEntropy\nopen Atlas\n"
    checked = set()
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ, LEAN_PATH=tmp + os.pathsep + lean_path)
        command = [lean, "-DwarningAsError=true"]
        for module in ("Attraction", "Models", "ModelDynamics", "ModelEntropy"):
            shutil.copyfile(verify.HERE / (module + ".lean"), Path(tmp) / (module + ".lean"))
            subprocess.run(command + ["-o", module + ".olean", module + ".lean"],
                           cwd=tmp, env=env, check=True)
        for start in range(0, len(pairs), batch_size):
            batch = pairs[start:start+batch_size]
            names = [name for name, _ in batch]
            # A single closed expression references every proof by name. Traversing its
            # dependencies once avoids visiting the same Mathlib lemmas thousands of times.
            reports = [*GENERAL, "Batch"] if start == 0 else ["Batch"]
            bundle = ",\n  ".join("⟨_, " + name + "⟩" for name in names)
            code = [head, *(source for _, source in batch),
                    "set_option maxRecDepth 8192 in",
                    f"def Batch : List {{p : Prop // p}} := [\n  {bundle}]",
                    *("#print axioms " + n for n in reports)]
            path = Path(tmp) / "Cases.lean"
            path.write_text("\n".join(code) + "\n", encoding="utf-8")
            result = subprocess.run(command + [path.name], cwd=tmp, env=env,
                                    encoding="utf-8", stdout=subprocess.PIPE)
            if result.returncode:
                print(result.stdout)
                result.check_returncode()
            verify.audit(result.stdout, reports)
            checked.update(names)
            print(f"Checked {len(checked)}/{len(pairs)} maps.", flush=True)
    if not pairs or len(checked) != len(pairs) or checked != {n for n, _ in pairs}:
        raise ValueError("Incomplete coverage")
    if emit:
        emit.write_text(head + "".join(s for _, s in pairs), encoding="utf-8")
    print(f"Lean proved attraction, mixing, dense periodic points and positive entropy for {len(checked)} maps. Only standard axioms used.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mathlib", type=Path)
    parser.add_argument("--all", action="store_true", help="Check all distinct maps")
    parser.add_argument("--batch-size", type=int, default=160)
    parser.add_argument("--emit", type=Path, help="Keep a file with all checked applications")
    args = parser.parse_args()
    if args.batch_size < 1:
        parser.error("--batch-size must be positive")
    data = json.loads(verify.REGISTRY.read_text(encoding="utf-8"))
    check(args.mathlib, declarations(data, args.all), args.batch_size, args.emit)


if __name__ == "__main__":
    main()
