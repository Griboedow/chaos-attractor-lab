"""Cross-check generated map arguments and batch auditing without installing Lean."""
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
import json
from pathlib import Path
import re
import subprocess
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import models
else:
    import models


class ModelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.registry = json.loads(models.verify.REGISTRY.read_text(encoding="utf-8"))

    def test_map_arguments(self):
        # Distinguish parameters whose permutation still gives the same arithmetic
        # certificate, e.g. the rotation frequencies in the solenoid update.
        cases = dict(models.declarations(self.registry, include_trials=True))
        self.assertEqual(len(cases), 2143)
        rows = list(self.registry["rows"])
        for table in self.registry["alternates"]:
            path = models.verify.REGISTRY.parent / "atlas-trials" / (table + ".json")
            rows.extend(json.loads(path.read_text(encoding="utf-8")))
        for row in rows:
            key = row["id"].replace("-", "_")
            p = row["params"]
            with self.subTest(case=key):
                src = cases.pop("AttractionCases." + key)
                theorem = src.split(" : Result ")[1]
                expr, proof = theorem.split(" := ")
                self.assertTrue(proof.startswith(f"Atlas.Entropy.{row['family']} Cases.{key}"))
                args = [int(x) for x in re.findall(r"-?\d+", expr)]
                if row["family"] == "solenoid":
                    self.assertEqual((p["p"], p["q"]), (3, 2))
                    rate = Fraction(row["bounds"]["radius"])
                    self.assertEqual(args, [p["d"], p["d"], p["b"], p["a"], p["u"],
                                             p["c"], p["l"], p["m"], p["h"], p["k"],
                                             p["v"], p["f"], p["j"], 0, 1,
                                             rate.numerator, rate.denominator])
                elif row["family"] == "graph":
                    rate = Fraction(p["r"], 100)
                    self.assertEqual(args, [p["t"], p["t"], p["a"], p["b"], p["d"],
                                             p["h"], p["c"], p["p"], p["r"], p["e"], p["f"],
                                             p["a"], p["b"], p["d"], p["h"], p["c"],
                                             p["p"], p["e"], p["f"], p["e"], 100, 1, 20,
                                             rate.numerator, rate.denominator])
                else:
                    if "hex" in p:
                        digits = [int(c, 16) for c in p["hex"]]
                    else:
                        digits = [x for point in p["digits"] for x in point]
                    size, rem = divmod(len(digits), 3)
                    self.assertEqual(rem, 0)
                    rate = Fraction(row["bounds"]["rate_upper"]) * 1000
                    self.assertEqual(args, [size, size, p["m"], *digits, 0, 2, rate, 1000])
        self.assertFalse(cases)

    def test_batch_coverage_and_rejection(self):
        pairs = models.declarations(self.registry)
        for failure in ("none", "missing", "extra_axiom", "kernel"):
            with self.subTest(failure=failure), tempfile.TemporaryDirectory() as work:
                emit = Path(work) / "applications.lean"
                seen = []

                def run(cmd, **kwargs):
                    if cmd[-1] != "Cases.lean":
                        return subprocess.CompletedProcess(cmd, 0)
                    src = (Path(kwargs["cwd"]) / cmd[-1]).read_text(encoding="utf-8")
                    seen.extend(re.findall(r"⟨_, (AttractionCases\.\w+)⟩", src))
                    reports = re.findall(r"#print axioms (\S+)", src)
                    output = "".join(f"'{name}' depends on axioms: [propext]\n"
                                     for name in reports)
                    if len(seen) > 25:
                        if failure == "kernel":
                            return subprocess.CompletedProcess(cmd, 1, output)
                        if failure == "extra_axiom":
                            output = output.replace("propext", "sorryAx")
                        if failure == "missing":
                            output = ""
                    return subprocess.CompletedProcess(cmd, 0, output)

                config = [models.verify.MATHLIB, json.dumps(["lean", "/example"])]
                with patch.object(subprocess, "check_output", side_effect=config), \
                        patch.object(subprocess, "run", run), redirect_stdout(StringIO()):
                    if failure == "none":
                        models.check(work, pairs, 25, emit)
                        self.assertEqual(seen, [name for name, _ in pairs])
                        self.assertEqual(emit.read_text(encoding="utf-8").count(" : Result "), 72)
                    else:
                        with self.assertRaises((ValueError, subprocess.CalledProcessError)):
                            models.check(work, pairs, 25, emit)
                        self.assertFalse(emit.exists())
                        self.assertEqual(len(seen), 50)


if __name__ == "__main__":
    unittest.main()
