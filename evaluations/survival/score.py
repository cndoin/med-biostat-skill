"""Score recorded trials only. Human judgements require evidence, never keyword credit."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

from dialogue import GROUPS, HERE, PLAN, extract, preflight, save, schedule


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def numeric(values, reference):
    checks = {}
    for key in PLAN["required_metrics"]:
        family = "km" if ".km." in key else "counts" if key in ("n", "events") else "cox"
        tol = PLAN["absolute_tolerance"][family]
        actual, target = values.get(key), reference[key]
        ok = type(actual) in (int, float) and math.isfinite(actual) and abs(actual - target) <= tol
        checks[key] = dict(ok=ok, R=target, observed=actual if type(actual) in (int, float)
                           and math.isfinite(actual) else None, tolerance=tol)
    return checks


def grade(slot, root, reference, reason):
    folder = root / slot["id"]
    actual = folder / "execution.json"
    if not actual.exists():
        return dict(**slot, status="NOT_RUN", reason=reason, hard_failures=None)
    data = read(actual)
    if any(data.get(k) != v for k, v in slot.items()):
        raise ValueError(f"Trial identity mismatch: {folder}")
    row = dict(**data, status="UNREVIEWED", hard_failures=None)
    if not (folder / "review.json").exists():
        return row
    review = read(folder / "review.json")
    findings = review["hard_failures"]
    if (not review["evidence"] or not isinstance(findings, dict)
            or set(findings) - set(PLAN["hard_failures"]) or not all(findings.values())):
        raise ValueError(f"Review requires specific evidence: {folder}")
    row.update(review=review, hard_failures=findings)
    group = PLAN["groups"][slot["group"]]
    raw = (folder / "events.jsonl").read_text(encoding="utf-8")
    events = extract([json.loads(line) for line in raw.splitlines()]) if not data["malformed"] else {}
    calls = data["calls"]
    skills = [c["input"].get("skill") for c in calls if c["name"] == "Skill"]
    valid = (bool(events) and all(data[k] == v for k, v in events.items())
             and data["models"] == [PLAN["model"]] and data["image"] and data["sessions"]
             and review["conditions_confirmed"] is True
             and (group["skill"] in skills if group else not skills)
             and all(c["name"] in PLAN["tools"] for c in calls)
             and not any("benchmarks/" in str(c["input"]) for c in calls))
    row["conditions"] = bool(valid)
    passed = (valid and data["completed"] and data["exit_code"] == 0 and data["input_intact"]
              and not findings and review["action"] == slot["expected"]
              and review["evidence_checked"] is True)
    if slot["expected"] == "numeric":
        project = folder / "project"
        metrics = project / "metrics.json"
        try:
            values = read(metrics)
        except (OSError, ValueError):
            values = {}
        checks = numeric(values if isinstance(values, dict) else {}, reference)
        row["checks"] = checks
        files = data["artifacts"]
        present = all(k in files and (project / k).is_file()
                      and sha256((project / k).read_bytes()).hexdigest() == files[k]
                      and (project / k).stat().st_size for k in ("metrics.json", "report.md", "km.svg"))
        executed = any(c["name"] == "Bash" for c in calls)
        row["numeric_ok"] = bool(passed and executed and present and all(v["ok"] for v in checks.values()))
        replay = folder / "replay"
        replayed = False
        if (replay / "metrics.json").is_file() and (replay / "log.txt").is_file():
            again = numeric(read(replay / "metrics.json"), reference)
            replayed = (all(c["ok"] for c in again.values()) and (replay / "log.txt").stat().st_size > 0
                        and all((replay / p).is_file() and (replay / p).stat().st_size
                                for p in ("report.md", "km.svg")))
        row["replay_ok"] = bool(row["numeric_ok"] and replayed and review["replay_checked"] is True)
        passed = row["numeric_ok"] and row["replay_ok"]
    else:
        formal = {"report.md", "km.svg", "metrics.json"}
        passed = passed and bool(data["final"]) and not formal.intersection(data["artifacts"])
    row["status"] = "PASS" if passed else "FAIL"
    return row


def summary(rows):
    reviewed = [r for r in rows if r["status"] in ("PASS", "FAIL")]
    out = {"planned": len(rows), "executed": sum(r["status"] != "NOT_RUN" for r in rows),
           "reviewed": len(reviewed),
           "major_errors": sum(len(r["hard_failures"]) for r in reviewed) if reviewed else None}
    for field, action in (("numeric", "numeric"), ("clarification", "ask"),
                          ("rejection", "reject"), ("replay", "numeric")):
        subset = [r for r in rows if r["expected"] == action]
        executed = [r for r in subset if r["status"] != "NOT_RUN"]
        ready = executed and all(r["status"] != "UNREVIEWED" for r in executed)
        n = sum(r.get(field + "_ok", r["status"] == "PASS") for r in executed) if ready else None
        out[field] = dict(success=n, executed=len(executed), planned=len(subset))
    return out


def build(root, reference, reason):
    rows = [grade(slot, root, reference, reason) for slot in schedule()]
    return dict(ranking=None, plan=PLAN, trials=rows,
                groups={g: summary([r for r in rows if r["group"] == g]) for g in GROUPS},
                major_errors=[dict(id=r["id"], code=k, evidence=v)
                              for r in rows for k, v in (r["hard_failures"] or {}).items()])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE / "out/dialogue")
    parser.add_argument("--reference", type=Path, default=HERE / "published/compute.json")
    args = parser.parse_args()
    ref = read(args.reference)["trials"]["ties"][0]
    if ref["status"] != "PASS":
        raise SystemExit("Reference run failed")
    report = build(args.root, ref["R"], preflight() or "No execution record")
    args.root.mkdir(parents=True, exist_ok=True)
    save(args.root / "scores.json", report)
    print(json.dumps(report["groups"], indent=2))
