"""Exercise the verifier with synthetic metrics, independent of the published run."""
import json
import unittest

from report import diagnostics, render
from run import risk_counts, HERE, COX, COUNTS, KM, compare, require_pass


class GateTests(unittest.TestCase):
    def setUp(self):
        self.spec = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
        self.ref = dict.fromkeys(COUNTS + KM + COX, 1)
        self.skill_risk = {k.replace(".km.", ".risk."): 1 for k in KM}
        self.ref.update(ph_chisq=2, ph_p=0.15)
        self.skill = dict.fromkeys(COUNTS + KM + COX, 1)
        self.skill.update(ph_rho=-0.5, ph_p=0.001)
        self.negative = {"missing_coding": {"ok": True}, "invalid_status": {"ok": True}}

    def test_distinct_ph_methods(self):
        require_pass(compare(self.skill, self.ref, self.spec), self.negative)

    def test_headline_separates_numerics_from_ph(self):
        result = dict(skill={**self.skill, **self.skill_risk}, R=self.ref, protocol=self.spec, data_sha256="test",
                      checks=compare(self.skill, self.ref, self.spec))
        headline = render(result).split("## 数据")[0]
        self.assertIn("数值复现通过；两种比例风险诊断给出不同信号，不判定比例风险假设成立。", headline)
        self.assertNotRegex(headline.replace("不判定比例风险假设成立", ""),
                            r"验证通过|假设成立|假设通过|PH.*(一致|均通过)")
        self.assertEqual(diagnostics(result)["assumption"], "not_determined")
        result["skill"]["ph_p"] = self.ref["ph_p"]
        self.assertNotIn("给出不同信号", render(result))

    def test_risk_counts_are_required(self):
        for key in self.skill_risk:
            with self.assertRaisesRegex(ValueError, key):
                risk_counts({**self.skill_risk, key: 0}, self.skill_risk)
            with self.assertRaisesRegex(ValueError, key):
                risk_counts(self.skill_risk, {**self.skill_risk, key: float("nan")})

    def test_every_mismatch_identified(self):
        for key in COUNTS + KM + COX:
            with self.subTest(metric=key), self.assertRaisesRegex(ValueError, key):
                checks = compare({**self.skill, key: 0}, self.ref, self.spec)
                require_pass(checks, self.negative)

    def test_missing_or_skipped_is_not_success(self):
        checks = compare(self.skill, self.ref, self.spec)
        for key in self.negative:
            partial = self.negative.copy()
            del partial[key]
            with self.assertRaises(ValueError):
                require_pass(checks, partial)
            partial[key] = {"ok": "SKIP"}
            with self.assertRaises(ValueError):
                require_pass(checks, partial)
        del checks["ci_high"]
        with self.assertRaises(ValueError):
            require_pass(checks, self.negative)

    def test_missing_or_nonfinite_metric(self):
        for values in (self.skill, self.ref):
            for key in list(values):
                original = values.pop(key)
                with self.assertRaisesRegex(ValueError, key):
                    compare(self.skill, self.ref, self.spec)
                values[key] = float("nan")
                with self.assertRaisesRegex(ValueError, key):
                    compare(self.skill, self.ref, self.spec)
                values[key] = original


if __name__ == "__main__":
    unittest.main()
