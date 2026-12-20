"""Mandatory public benchmark. Any missing step or artifact is a failure."""
import csv
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import shutil
from uuid import uuid4
from xml.etree import ElementTree

from report import diagnostics, records, render

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
GROUPS = ("male", "female")
DAYS = (90, 180, 365)
COUNTS = ("input", "excluded", "n", "events", "male.n", "male.events",
          "female.n", "female.events")
KM = tuple(f"{sex}.km.{day}" for sex in GROUPS for day in DAYS)
COX = ("hr", "ci_low", "ci_high")
NEGATIVES = {"missing_coding", "invalid_status"}


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def compare(skill, ref, spec):
    checks = {}
    for family, keys in (("counts", COUNTS), ("km", KM), ("cox", COX)):
        tol = spec["absolute_tolerance"][family]
        for key in keys:
            a, b = skill.get(key), ref.get(key)
            if not all(type(x) in (int, float) and math.isfinite(x) for x in (a, b)):
                raise ValueError(f"Missing or nonfinite {key}: skill={a}, R={b}")
            error = abs(a - b)
            checks[key] = dict(skill=a, R=b, abs_diff=error, tolerance=tol, ok=error <= tol)
    # Distinct PH methods. Require both diagnostics without scoring their difference.
    for label, values, stat in (("skill", skill, "ph_rho"), ("R", ref, "ph_chisq")):
        p, x = values.get("ph_p"), values.get(stat)
        if not all(type(v) in (int, float) and math.isfinite(v) for v in (p, x)):
            raise ValueError(f"{label}: missing or nonfinite {stat} or ph_p")
        if not (0 <= p <= 1 and (abs(x) <= 1 if label == "skill" else x >= 0)):
            raise ValueError(f"{label}: invalid {stat}={x}, ph_p={p}")
    return checks


def risk_counts(skill, ref):
    checks = {}
    for group in GROUPS:
        for day in DAYS:
            key = f"{group}.risk.{day}"
            a, b = skill[key], ref[key]
            if type(a) is not int or a < 0 or a != b:
                raise ValueError(f"{key}: skill={a}, R={b}, tolerance=0")
            checks[key] = dict(skill=a, R=b, abs_diff=0, tolerance=0, ok=True)
    return checks


class Clarification(Exception):
    pass


def invoke(data, protocol, chart, expected=0):
    cmd = [sys.executable, HERE / "analyze.py", data, protocol, chart]
    result = subprocess.run(cmd, capture_output=True, encoding="utf-8")
    if expected == 0 and result.returncode == 3 and "Traceback" not in result.stderr:
        reply = json.loads(result.stdout)
        if reply.get("state") == "needs_clarification" and "metrics" not in reply and not chart.exists():
            raise Clarification(reply["error"])
    if result.returncode != expected or "Traceback" in result.stderr:
        raise RuntimeError(f"{chart.stem}: expected exit {expected}, got {result.returncode}"
                           f"\n{result.stderr}\n{result.stdout}")
    return json.loads(result.stdout)


def negative_tests(tmp, data, spec):
    missing = tmp / "missing.json"
    save(missing, {k: v for k, v in spec.items() if k != "status"})
    bad = tmp / "bad.csv"
    with data.open(encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f))
    rows[1][rows[0].index("status")] = "9"
    with bad.open("w", encoding="utf-8", newline="") as f:
        csv.writer(f).writerows(rows)

    tests = {}
    for name, path, config, code, state, words in (
        ("missing_coding", data, missing, 3, "needs_clarification",
         ("status", "event", "censored", "?")),
        ("invalid_status", bad, HERE / "protocol.json", 2, "invalid_input", ("status", "9")),
    ):
        svg = tmp / f"{name}.svg"
        reply = invoke(path, config, svg, expected=code)
        if (reply.get("ok") is not False or reply.get("state") != state
                or "metrics" in reply or svg.exists()
                or not all(w in reply.get("error", "") for w in words)):
            raise ValueError(f"{name}: unexpected response or analysis artifact: {reply}")
        tests[name] = dict(ok=True, exit_code=code, state=state, message=reply["error"])
    return tests


def require_pass(checks, negatives):
    if set(checks) != set(COUNTS + KM + COX) or set(negatives) != NEGATIVES:
        raise ValueError("Incomplete benchmark: missing required comparisons or negative tests")
    failures = [f"{k}: {v}" for k, v in {**checks, **negatives}.items()
                if v.get("ok") is not True]
    if failures:
        raise ValueError("\n".join(failures))


def run(tmp, result):
    protocol = HERE / "protocol.json"
    spec = json.loads(protocol.read_text(encoding="utf-8"))
    result["protocol"] = spec
    data = tmp / "lung.csv"
    subprocess.run(["Rscript", "--vanilla", HERE / "export.R", data], check=True)
    actual = hashlib.sha256(data.read_bytes()).hexdigest()
    result["data_sha256"] = actual
    if actual != spec["sha256"]:
        raise ValueError(f"lung.csv SHA-256: expected {spec['sha256']}, got {actual}")

    chart = tmp / "km.svg"
    reply = invoke(data, protocol, chart)
    if reply.get("ok") is not True:
        raise ValueError(f"Skill failed: {reply}")
    skill = result["skill"] = reply["metrics"]
    lines = ElementTree.parse(chart).findall("{http://www.w3.org/2000/svg}polyline")
    if len(lines) != 2 or any(not line.get("points") for line in lines):
        raise ValueError("km.svg: expected two KM curves")

    reference = tmp / "reference.csv"
    r = subprocess.run(["Rscript", "--vanilla", HERE / "reference.R", reference],
                       stdout=subprocess.PIPE, check=True, encoding="utf-8")
    with reference.open(encoding="utf-8", newline="") as f:
        ref = result["R"] = {row["metric"]: float(row["value"]) for row in csv.DictReader(f)}
    versions = {"python": platform.python_version(), "platform": platform.system(),
                "R": r.stdout.splitlines()}
    for line in (HERE / "requirements.txt").read_text().splitlines():
        name = line.split("==")[0]
        try:
            versions[name] = version(name)
        except PackageNotFoundError:
            # Other stacks may have different transitive dependencies.
            if name in ("numpy", "pandas", "scipy", "statsmodels"):
                raise
            versions[name] = None
    result["versions"] = versions

    result["checks"] = compare(skill, ref, spec)
    result["risk_counts"] = risk_counts(skill, ref)
    result["negative_tests"] = negative_tests(tmp, data, spec)
    require_pass(result["checks"], result["negative_tests"])
    result["ph_diagnostics"] = diagnostics(result)
    result["input_status"] = "complete"
    report = render(result)
    for key, record in records(result).items():
        save(OUT / "records" / f"{key}.json", record)
    (OUT / "km.svg").write_bytes(chart.read_bytes())
    (OUT / "report.md").write_text(report, encoding="utf-8")


def main():
    OUT.mkdir(exist_ok=True)
    for name in ("report.md", "km.svg", "results.json", "compute.json"):
        (OUT / name).unlink(missing_ok=True)
    record_dir = OUT / "records"
    record_dir.mkdir(exist_ok=True)
    for old in record_dir.glob("*.json"):
        old.unlink()
    result = {"status": "FAIL"}
    try:
        tmp = OUT / uuid4().hex
        tmp.mkdir()
        try:
            run(tmp, result)
        finally:
            shutil.rmtree(tmp)
    except Clarification as exc:
        result = {"status": "NEEDS_CLARIFICATION", "column": "status", "question": str(exc)}
        print(str(exc))
        return 3
    except Exception as exc:
        result["error"] = str(exc)
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1
    else:
        result["status"] = "PASS"
        print(f"PASS: {len(result['checks'])} comparisons, both PH diagnostics, "
              f"KM plot and {len(result['negative_tests'])} negative tests. See {OUT}")
        return 0
    finally:
        save(OUT / "results.json", result)


if __name__ == "__main__":
    sys.exit(main())
