"""Standard-library tests of the runner. No Lean installation is needed."""
from contextlib import redirect_stdout, redirect_stderr
from io import StringIO
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import verify
else:
    import verify


class RunnerTests(unittest.TestCase):
    def test_partition(self):
        registry = json.loads(verify.REGISTRY.read_text(encoding="utf-8"))
        for full, size in [(False, None), (False, 1), (False, 100), (True, 128)]:
            with self.subTest(full=full, size=size):
                common, cases = verify.declarations(registry, full)
                emitted = []

                def fake_check(_mathlib, source, names):
                    text = source.read_text(encoding="utf-8")
                    self.assertTrue(text.startswith(common + "\n"))
                    self.assertEqual(names[:len(verify.THEOREMS)], list(verify.THEOREMS))
                    emitted.append(text[len(common)+1:text.index("#print axioms ")])
                    return set(names)

                with patch.object(verify, "check", fake_check), redirect_stdout(StringIO()):
                    verify.verify(None, common, cases, size)
                width = size or len(cases)
                self.assertEqual(len(emitted), (len(cases)+width-1)//width)
                self.assertEqual([s.count("theorem Cases.") for s in emitted],
                                 [min(width, len(cases)-i) for i in range(0, len(cases), width)])
                self.assertEqual("".join(emitted), "".join(src+"\n" for _, src in cases))

    def test_reports(self):
        valid = "'A' depends on axioms: [propext, Quot.sound]\n"
        other = "'B' does not depend on any axioms\n"
        self.assertEqual(verify.audit(valid+other, ["A", "B"]), {"A", "B"})
        for faulty in ["", other, valid*2, valid+other, valid.replace("propext", "sorryAx"),
                       valid.replace("propext", "Lean.ofReduceBool"), valid.rstrip()[:-1]]:
            with self.subTest(output=faulty), self.assertRaises(ValueError):
                verify.audit(faulty, ["A"])

    def test_repeated_case_across_batches(self):
        with patch.object(verify, "check", side_effect=lambda _, __, names: set(names)):
            with self.assertRaisesRegex(ValueError, "across batches"):
                verify.verify(None, "", [("Cases.a", "x"), ("Cases.a", "x")], 1)

    def test_failed_second_batch_leaves_no_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "output.lean"
            calls = []

            def fake_run(args, **kwargs):
                calls.append(args)
                code = Path(args[-1]).read_text(encoding="utf-8")
                names = [s.removeprefix("#print axioms ") for s in code.splitlines()
                         if s.startswith("#print axioms ")]
                reports = "".join(f"'{n}' depends on axioms: [propext]\n" for n in names)
                return subprocess.CompletedProcess(args, int(len(calls) == 2), reports)

            stream = StringIO()
            with patch.object(subprocess, "check_output", return_value=verify.MATHLIB), \
                    patch.object(subprocess, "run", fake_run), redirect_stdout(stream), \
                    self.assertRaises(subprocess.CalledProcessError):
                verify.main([tmp, "--batch-size", "20", "--emit", str(path)])
            self.assertEqual(len(calls), 2)
            self.assertFalse(path.exists())
            self.assertNotIn("Lean passed", stream.getvalue())

    def test_invalid_size(self):
        for size in ["0", "-1", "1.5"]:
            with self.subTest(size=size), redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                verify.main([".", "--batch-size", size])


if __name__ == "__main__":
    unittest.main()
