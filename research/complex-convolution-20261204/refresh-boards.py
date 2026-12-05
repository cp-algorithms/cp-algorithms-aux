"""Read the complete accepted histories at a fixed submission ID on each convolution board."""
import argparse
from datetime import datetime, timezone
import gzip
import json

import requests

from measure import here, tasks

parser = argparse.ArgumentParser()
parser.add_argument("label")
label = parser.parse_args().label
assert label.isalnum()
url = "https://v3.api.judge.yosupo.jp/submissions"
session = requests.Session()
def get(problem, skip, limit):
    response = session.get(url, params=dict(problem=problem,status="AC",order="-id",skip=skip,limit=limit),
                           timeout=(10,35))
    response.raise_for_status()
    return response.json()

first = {problem:get(problem, 0, 1) for problem in tasks.values()}
total = sum(page["count"] for page in first.values())
print("Accepted histories before current-test filtering:", total,
      {p:q["count"] for p,q in first.items()}, flush=True)
summaries, all_rows = {}, {}
for problem, initial in first.items():
    newest = initial["submissions"][0]["id"]
    count = initial["count"]
    rows = {}
    skip = 0
    while len(rows) < count:
        page = get(problem, skip, 1000)
        for r in page["submissions"]:
            assert r["problem_name"] == problem and r["status"] == "AC"
            if r["id"] <= newest:
                rows[r["id"]] = (r["id"], r.get("user_name"), round(r["time"]*1000), r["is_latest"])
        if len(rows) != count:
            assert len(page["submissions"]) == 1000 and len(rows) < count
            skip += 990
    all_rows[problem] = list(rows.values())
    current = [r for r in rows.values() if r[3]]
    best = {}
    for name in ("adamant","Aiyiyi"):
        mine = [r for r in current if r[1] == name]
        r = min(mine, key=lambda v:(v[2],v[0]))
        best[name] = dict(id=r[0],ms=r[2],accepted=sum(t[1] == name for t in rows.values()),current=len(mine))
    time = best["adamant"]["ms"]
    faster = [r for r in current if r[2] < time]
    tied = [r for r in current if r[2] == time and r[1] != "adamant"]
    fastest = min(r[2] for r in current)
    sums = dict(accepted=count,newest=newest,current=len(current),best=best,fastest_ms=fastest,
                other_faster=len(faster),other_tied=len(tied),
                fastest_entries=[r[0] for r in current if r[2] == fastest])
    summaries[problem] = sums
    print(problem, sums, flush=True)
assert sum(len(rows) for rows in all_rows.values()) == total
with (here / ("boards-" + label + ".json.gz")).open("xb") as f:
    f.write(gzip.compress(json.dumps(all_rows,separators=(",",":")).encode(),mtime=0))
with (here / ("standings-" + label + ".json")).open("x") as f:
    json.dump(dict(utc=datetime.now(timezone.utc).isoformat(),total=total,problems=summaries),f,indent=2)
print("Checked", total, "/", total, flush=True)
