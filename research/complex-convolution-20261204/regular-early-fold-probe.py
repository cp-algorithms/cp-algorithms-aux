"""Probe the early-fold 998244353 check: it must accept the exact cubic result and reject planted corruptions."""
import json, os, subprocess, sys
import numpy as np
from prepare import here, store, work
from quarters import once
from measure import catalog, tasks, seed_so

name = "regular-early-fold-cubic-padded-short"
src = (work / (name + ".cpp")).read_text()
check = "    if(!product_check::certify_prepared(answer)) return false;"
store(name + "-probe", once(src, check, """    if(const char* e=std::getenv("LC_CORRUPT")) {
        size_t k=std::strtoull(e,nullptr,10)%answer.size();
        answer[k]=answer[k]+1==998244353?0:answer[k]+1;
    }
    bool accepted=product_check::certify_prepared(answer);
    std::fputs(accepted?"accepted\\n":"rejected\\n",stderr);
    if(!accepted) return false;"""))
exe = work / (name + "-probe")
subprocess.run(["g++", "-O2", "-std=c++23", "-march=znver3", "-w", str(work / (name + "-probe.cpp")), "-o", str(exe)], check=True)
data = catalog / tasks["regular"]
rows = []
for path in sorted((data / "in").glob("*.in")):
    with path.open("rb") as f: n, m = map(int, f.readline().split())
    if not (n + m - 1 > 786432 and max(n, m) <= 524288 and min(n, m) >= 64): continue
    want = np.fromfile(data / "out" / (path.stem + ".out"), dtype=np.int64, sep=" ")
    for corrupt in (None, 0, 5, n + m - 2, 524287, 524288, 700001):
        env = dict(os.environ, LD_PRELOAD=str(seed_so), LC_FFT_SEED="1")
        if corrupt is not None: env["LC_CORRUPT"] = str(corrupt)
        with path.open("rb") as f: out = subprocess.run([exe], stdin=f, capture_output=True, env=env, check=True, timeout=60)
        verdicts = out.stderr.decode().split()
        ok = np.array_equal(np.fromstring(out.stdout, dtype=np.int64, sep=" "), want)
        rows.append(dict(case=path.stem, corrupt=corrupt, verdicts=verdicts, correct=bool(ok)))
        assert ok, (path.stem, corrupt)
clean = [r for r in rows if r["corrupt"] is None]
bad = [r for r in rows if r["corrupt"] is not None]
print("clean runs", len(clean), "accepted", sum(r["verdicts"] == ["accepted"] for r in clean), "no cubic", sum(not r["verdicts"] for r in clean))
print("corrupted runs", len(bad), "rejected", sum(r["verdicts"] == ["rejected"] for r in bad), "accepted", sum("accepted" in r["verdicts"] for r in bad), "no cubic", sum(not r["verdicts"] for r in bad))
with (here / "regular-early-fold-probe.json").open("x") as f: json.dump(rows, f, indent=1)
