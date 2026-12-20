"""Exercise the verifier with synthetic metrics, independent of the published run."""
import json
import unittest

from run import HERE, COX, COUNTS, KM, compare, require_pass


class GateTests(unittest.TestCase):
    def setUp(self):
        self.spec = json.loads((HERE / "protocol.json").read_text(encoding="utf-8"))
        self.ref = dict.fromkeys(COUNTS + KM + COX, 1)
        self.ref.update(ph_chisq=2, ph_p=0.15)
        self.skill = dict.fromkeys(COUNTS + KM + COX, 1)
        self.skill.update(ph_rho=-0.5, ph_p=0.001)
        self.negative = {"missing_coding": {"ok": True}, "invalid_status": {"ok": True}}

    def test_distinct_ph_methods(self):
        require_pass(compare(self.skill, self.ref, self.spec), self.negative)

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
