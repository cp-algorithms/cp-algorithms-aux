"""Post one checked release under the 4 Dec standing permission, then watch and record the verdict.

usage: judge-claude.py PROBLEM NAME CASES submit|watch
"""
import fcntl, json, sys
from datetime import datetime, timezone
from hashlib import sha256
from measure import here, work

sys.path.insert(0, str(work.parent / "lc-reclaim-20261202/judge"))
import judge_io

problem, name, count, action = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
raw = (work / (name + ".cpp")).read_bytes()
digest = sha256(raw).hexdigest()
dest = here / (name + ".cpp")
if dest.exists(): assert dest.read_bytes() == raw
else: dest.write_bytes(raw)
out = here / "judge" / name
out.mkdir(parents=True, exist_ok=True)
judge_io.root, judge_io.old, judge_io.problems = out, here, {problem: (dest.name, digest, count)}
import submit_checked
receipt = out / (problem + "-receipt.json")
if action == "submit":
    with (work / "publication.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if receipt.exists(): raise SystemExit("Already submitted " + receipt.read_text())
        queue = judge_io.get("/monitoring")["task_queue"]
        if queue["pending_tasks"] or queue["running_tasks"]: raise SystemExit(f"Deferred; judge queue {queue}")
        recent = judge_io.get("/submissions", user="adamant", order="-id", limit=20)["submissions"]
        terminal = {"AC", "WA", "TLE", "RE", "MLE", "OLE", "CE", "IE", "PE", "FAIL", "UNKNOWN"}
        if any(r["status"] not in terminal for r in recent): raise SystemExit("Deferred; an account submission is running")
        before = out / "before.json"
        if not before.exists():
            with before.open("x") as f:
                json.dump(dict(utc=datetime.now(timezone.utc).isoformat(), queue=queue, last_id=recent[0]["id"],
                               last_utc=recent[0]["submission_time"], source=digest,
                               authorization="December 4 standing permission for occasional submissions"), f, indent=2)
        submit_checked.submit()
else:
    if (out / "verdicts.json").exists(): print((out / "verdicts.json").read_text())
    else: submit_checked.watch()
