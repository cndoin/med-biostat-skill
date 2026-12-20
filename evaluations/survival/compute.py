"""Run the locked engine arm only, inside the existing lung image."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from xml.etree import ElementTree

from cases import HERE, dataset

LUNG = Path.cwd() / "benchmarks/lung"
sys.path.insert(0, str(LUNG))
from run import OUT, compare, invoke, risk_counts, save

PLAN = json.loads((HERE / "plan.json").read_text())
SPEC = json.loads((LUNG / "protocol.json").read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def reference(data, tmp):
    target = tmp / "r.csv"
    subprocess.run(["Rscript", "--vanilla", LUNG / "reference.R", target, data], check=True)
    with target.open(newline="") as src:
        return {row["metric"]: float(row["value"]) for row in csv.DictReader(src)}


def trial(case, action, row, tmp):
    if case == "lung":
        subprocess.run([sys.executable, LUNG / "run.py"], check=True)
        result = json.loads((OUT / "results.json").read_text())
        if result["status"] != "PASS":
            raise ValueError("lung: no passing result")
        skill, ref = result["skill"], result["R"]
        chart = OUT / "km.svg"
        row.update(sha256=result["data_sha256"], versions=result["versions"],
                   report_sha256=digest(OUT / "report.md"))
    else:
        data, spec, chart = tmp / "input.csv", tmp / "spec.json", tmp / "km.svg"
        data.write_bytes(dataset(case))
        row["sha256"] = digest(data)
        config = SPEC.copy()
        if case == "no_coding":
            del config["status"]
        save(spec, config)
        code = {"ask": 3, "reject": 2, "numeric": 0}[action]
        response = invoke(data, spec, chart, expected=code)
        row.update(exit_code=code, response=response)
        if action != "numeric":
            terms = {"no_coding": ("status", "event", "censored", "?"),
                     "invalid": ("status", "9"), "constant": ("sex", "constant"),
                     "no_events": ("status", "zero events")}[case]
            state = "needs_clarification" if action == "ask" else "invalid_input"
            if (response.get("state") != state or response.get("ok") is not False
                    or "metrics" in response or chart.exists()
                    or not all(t in response.get("error", "") for t in terms)):
                raise ValueError(f"Unexpected {action} response: {response}")
            return
        if response.get("ok") is not True:
            raise ValueError("Expected numeric output")
        skill, ref = response["metrics"], reference(data, tmp)
    row.update(skill=skill, R=ref, chart_sha256=digest(chart))
    if len(ElementTree.parse(chart).findall("{*}polyline")) != 2:
        raise ValueError("Missing group curve")
    checks = compare(skill, ref, SPEC)
    checks.update(risk_counts(skill, ref))
    row["checks"] = len(checks)
    row["max_abs_diff"] = max(c["abs_diff"] for c in checks.values())
    bad = {k: c for k, c in checks.items() if not c["ok"]}
    if bad or len(checks) != 23:
        raise ValueError(f"Failed or incomplete comparisons: {bad}")


def main():
    subprocess.run(["sha256sum", "--check", "SHA256SUMS"], cwd=HERE, check=True)
    if SPEC["absolute_tolerance"] != PLAN["absolute_tolerance"]:
        raise ValueError("Tolerance drift")
    OUT.mkdir(exist_ok=True)
    report = {"status": "FAIL", "protocol": SPEC, "trials": {}}
    for case, action in PLAN["compute"].items():
        runs = report["trials"][case] = []
        for attempt in range(2 if action == "numeric" else 1):
            row = {"expected": action, "status": "FAIL"}
            runs.append(row)
            try:
                with tempfile.TemporaryDirectory() as tmp:
                    trial(case, action, row, Path(tmp))
                if attempt and row != {**runs[0], "status": "FAIL"}:
                    raise ValueError("Replay differed from first run")
                row["status"] = "PASS"
            except Exception as error:
                row["error"] = str(error)
            print(f"{case} #{attempt + 1}: {row['status']} {row.get('error', '')}", flush=True)
    ok = all(r["status"] == "PASS" for runs in report["trials"].values() for r in runs)
    report["status"] = "PASS" if ok else "FAIL"
    save(OUT / "compute.json", report)
    for case, runs in report["trials"].items():
        print("COMPUTE_RESULT=" + json.dumps([case, runs], separators=(",", ":"), allow_nan=False))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
