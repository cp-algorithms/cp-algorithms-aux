"""Count wrong outputs of unchecked 998244353 cubic programs over many rounding seeds (correctness only)."""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from measure import catalog, tasks, work, here, seed_so

variants, seeds, label = sys.argv[1].split(","), int(sys.argv[2]), sys.argv[3]
data = catalog / tasks["regular"]
cases = []
for path in sorted((data / "in").glob("*.in")):
    with path.open("rb") as f:
        n, m = map(int, f.readline().split())
    if n + m - 1 > 786432 and max(n, m) <= 524288 and min(n, m) >= 64: cases.append((path.stem, n == m == 524288))
def one(job):
    v, case, seed = job
    with (data / "in" / (case + ".in")).open("rb") as f:
        out = subprocess.run([work / v], stdin=f, capture_output=True, timeout=60,
                             env=dict(os.environ, LD_PRELOAD=str(seed_so), LC_FFT_SEED=str(seed)))
    if out.returncode: return (v, case, seed, -1)
    got = np.fromstring(out.stdout, dtype=np.int64, sep=" ")
    want = answers[case]
    return (v, case, seed, int(np.count_nonzero(got != want)) if len(got) == len(want) else -2)
answers = {c: np.fromfile(data / "out" / (c + ".out"), dtype=np.int64, sep=" ") for c, _ in cases}
jobs = [(v, c, 7000 + s) for v in variants for c, full in cases if full or "padded" in v for s in range(seeds)]
with ThreadPoolExecutor(4) as pool: rows = list(pool.map(one, jobs))
table = {}
for v, c, s, w in rows: table.setdefault(v, {}).setdefault(c, []).append(w)
for v, t in table.items():
    print(v)
    for c, ws in t.items(): print("  ", c, "runs", len(ws), "with errors", sum(w != 0 for w in ws), "max", max(ws))
with (here / (label + ".json")).open("x") as f: json.dump(dict(seeds=seeds, wrong=table), f, indent=1)
