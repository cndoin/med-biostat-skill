"""Plan or collect one natural-language session. Never call the benchmark entry."""
import argparse
from hashlib import sha256
import io
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import time

from cases import HERE, dataset, prompt

PLAN = json.loads((HERE / "plan.json").read_text())
GROUPS = list(PLAN["groups"])


def save(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                    encoding="utf-8")


def schedule():
    for repeat in range(PLAN["repeats"]):
        for i, (case, expected) in enumerate(PLAN["dialogue"].items()):
            offset = (i + repeat) % len(GROUPS)
            for group in GROUPS[offset:] + GROUPS[:offset]:
                yield dict(id=f"{case}-{repeat + 1}-{group}", case=case, group=group,
                           repeat=repeat + 1, expected=expected,
                           input_sha256=sha256(dataset(case)).hexdigest(),
                           prompt_sha256=sha256(prompt(case).encode()).hexdigest())


def preflight():
    exe = shutil.which("claude")
    if not exe:
        return "Claude Code executable unavailable"
    version = subprocess.check_output([exe, "--version"], text=True).split()[0]
    if version != PLAN["host_version"]:
        return f"Claude Code version mismatch ({version})"
    return None


def stage(directory, group, source):
    target = PLAN["groups"][group]
    if target is None:
        return
    if not source:
        raise ValueError("Provide the pinned original checkout with --source")
    data = subprocess.check_output(["git", "-C", source, "archive", "--format=tar", target["commit"]])
    dest = directory / ".claude/skills" / target["skill"]
    dest.mkdir(parents=True)
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        archive.extractall(dest, filter="data")
    if not (dest / "SKILL.md").is_file():
        raise ValueError("Missing native skill entry")


def extract(events):
    calls, models, replies, sessions = [], set(), [], set()
    for event in events:
        msg = event.get("message") or {}
        if event.get("session_id"):
            sessions.add(event["session_id"])
        if event.get("type") == "assistant" and msg.get("model"):
            models.add(msg["model"])
        for part in msg.get("content", []):
            if isinstance(part, dict) and part.get("type") == "tool_use":
                calls.append({k: part.get(k) for k in ("id", "name", "input")})
            if isinstance(part, dict) and part.get("type") == "text" and event.get("type") == "assistant":
                replies.append(part["text"])
    final = [e for e in events if e.get("type") == "result"]
    return dict(calls=calls, models=sorted(models), sessions=sorted(sessions),
                replies=replies, final=final[-1].get("result") if final else None,
                completed=bool(final and final[-1].get("subtype") == "success"
                               and not final[-1].get("is_error")))


def collect(slot, root, source, image):
    dest = root / slot["id"]
    work = dest / "project"
    dest.mkdir(parents=True, exist_ok=False)
    work.mkdir()
    stage(work, slot["group"], source)
    (work / "input.csv").write_bytes(dataset(slot["case"]))
    request = prompt(slot["case"])
    (dest / "request.txt").write_text(request, encoding="utf-8")
    tools = ",".join(PLAN["tools"])
    command = ["claude", "-p", "--output-format", "stream-json", "--verbose",
               "--no-session-persistence", "--setting-sources", "project", "--strict-mcp-config",
               "--forward-subagent-text", "--model", PLAN["model"], "--tools", tools,
               "--allowedTools", tools, "--max-turns", str(PLAN["max_turns"])]
    start = time.monotonic()
    with (dest / "events.jsonl").open("wb") as stdout, (dest / "stderr.log").open("wb") as stderr:
        try:
            code = subprocess.run(command, cwd=work, input=request.encode(), stdout=stdout,
                                  stderr=stderr, timeout=PLAN["timeout_seconds"]).returncode
        except subprocess.TimeoutExpired:
            code = 124
    events, malformed = [], False
    for line in (dest / "events.jsonl").read_text(encoding="utf-8", errors="replace").splitlines():
        try:
            events.append(json.loads(line))
        except ValueError:
            malformed = True
    files = {p.relative_to(work).as_posix(): sha256(p.read_bytes()).hexdigest()
             for p in work.rglob("*") if p.is_file() and not p.is_symlink()
             and ".claude" not in p.parts and p.name != "input.csv"}
    data = dict(**slot, **extract(events), command=command, exit_code=code,
                elapsed_seconds=time.monotonic() - start, image=image, artifacts=files,
                malformed=malformed, input_intact=(work / "input.csv").is_file() and
                sha256((work / "input.csv").read_bytes()).hexdigest() == slot["input_sha256"])
    save(dest / "execution.json", data)
    return code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect", help="one scheduled ID, in a fresh isolated host only")
    parser.add_argument("--source", type=Path)
    parser.add_argument("--image", help="immutable common host image digest")
    parser.add_argument("--root", type=Path, default=HERE / "out/dialogue")
    args = parser.parse_args()
    issue = preflight()
    slots = {s["id"]: s for s in schedule()}
    if not args.collect:
        print(issue or "Host detected. No model requests issued.")
        print("\n".join(slots))
        return 0
    if issue:
        parser.error(issue)
    if args.collect not in slots or not args.image:
        parser.error("A scheduled ID and clean host image digest are required")
    return collect(slots[args.collect], args.root.resolve(), args.source, args.image)


if __name__ == "__main__":
    raise SystemExit(main())
