"""Run after the canonical Docker benchmark, in the same container."""
import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

from run import HERE, OUT, diagnostics, records, render, risk_counts


class ReportTests(unittest.TestCase):
    def test_public_artifacts(self):
        result = json.loads((OUT / "results.json").read_text())
        report = (OUT / "report.md").read_text(encoding="utf-8")
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["input_status"], "complete")
        self.assertEqual(report, render(result))
        self.assertIn("数值复现通过；两种比例风险诊断给出不同信号，不判定比例风险假设成立。",
                      report.split("## 数据")[0])
        self.assertTrue(diagnostics(result)["signals_differ_at_0.05"])
        self.assertEqual(result["ph_diagnostics"], diagnostics(result))
        self.assertEqual(risk_counts(result["skill"], result["R"]), result["risk_counts"])
        links = set(re.findall(r"\]\(records/([\w.]+)\.json\)", report))
        expected = records(result)
        self.assertEqual(len(expected), 25)
        self.assertEqual(links, set(expected))
        for key in links:
            self.assertEqual(json.loads((OUT / "records" / (key + ".json")).read_text()), expected[key])

    def test_no_report_without_coding(self):
        # Use the same runner, same public dataset, and a previously populated output directory.
        with tempfile.TemporaryDirectory(dir=HERE.parent) as tmp:
            case = HERE.parent / tmp
            for item in HERE.iterdir():
                if item.is_file():
                    shutil.copy(item, case)
            shutil.copytree(OUT, case / "out")
            spec = json.loads((case / "protocol.json").read_text())
            del spec["status"]
            (case / "protocol.json").write_text(json.dumps(spec))
            proc = subprocess.run([sys.executable, case / "run.py"], text=True, capture_output=True)
            self.assertEqual(proc.returncode, 3, proc.stderr)
            self.assertNotIn("Traceback", proc.stderr)
            out = case / "out"
            result = json.loads((out / "results.json").read_text())
            self.assertEqual(set(result), {"status", "column", "question"})
            self.assertEqual(result["status"], "NEEDS_CLARIFICATION")
            self.assertEqual(result["column"], "status")
            self.assertRegex(result["question"], r"status.*event.*censored.*\?")
            self.assertEqual(proc.stdout.strip(), result["question"])
            self.assertEqual([p.name for p in out.rglob("*") if p.is_file()], ["results.json"])


if __name__ == "__main__":
    unittest.main()
