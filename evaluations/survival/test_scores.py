"""Offline regression tests. No model, API call or official trial is involved."""
import json
import tempfile
import unittest
from pathlib import Path

from dialogue import PLAN, extract, save, schedule
from score import build, grade, numeric


class ScoreTests(unittest.TestCase):
    def test_identical_inputs_and_zero_denominators(self):
        with tempfile.TemporaryDirectory() as tmp:
            result = build(Path(tmp), {}, "unavailable")
        self.assertEqual(len(result["trials"]), 36)
        self.assertIsNone(result["ranking"])
        for case in PLAN["dialogue"]:
            rows = [r for r in result["trials"] if r["case"] == case]
            self.assertEqual(len(rows), 6)
            self.assertEqual(len({(r["input_sha256"], r["prompt_sha256"]) for r in rows}), 1)
        for group in result["groups"].values():
            self.assertEqual(group["executed"], 0)
            self.assertIsNone(group["major_errors"])
            self.assertIsNone(group["numeric"]["success"])
            self.assertEqual(group["clarification"]["planned"], 6)

    def test_numeric_missing_and_invalid(self):
        ref = dict.fromkeys(PLAN["required_metrics"], 1)
        for value in (None, True, float("nan"), 2):
            self.assertFalse(numeric(dict(ref, hr=value), ref)["hr"]["ok"])
        self.assertFalse(numeric({}, ref)["events"]["ok"])

    def test_trigger_alone_and_hard_failures_cannot_pass(self):
        slot = next(s for s in schedule() if s["group"] == "med" and s["case"] == "no_coding")
        event = dict(type="assistant", session_id="test",
                     message=dict(model=PLAN["model"], content=[dict(type="text", text="status?")]))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dest = root / slot["id"]
            dest.mkdir()
            (dest / "events.jsonl").write_text(json.dumps(event))
            save(dest / "execution.json", dict(**slot, **extract([event]), malformed=False,
                 image="test", exit_code=0, artifacts={}, input_intact=True))
            self.assertEqual(grade(slot, root, {}, "")["status"], "UNREVIEWED")
            for errors in ({}, {"guess_coding": "fixture"}):
                save(dest / "review.json", dict(action="ask", conditions_confirmed=True,
                     evidence_checked=True, evidence="fixture", hard_failures=errors))
                result = grade(slot, root, {}, "")
                self.assertEqual(result["status"], "FAIL")
                self.assertEqual(result["hard_failures"], errors)


if __name__ == "__main__":
    unittest.main()
