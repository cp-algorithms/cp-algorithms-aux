"""Measure both Large arithmetic engines with the same local input and output files."""
import fcntl
import hashlib
import json
import os
import random
from statistics import median
import subprocess
import tempfile
import time
from judge import checked, save
from measure import catalog, hash_file, here, seed_so, tasks, work

task = catalog/tasks["large"]
manifest = json.loads((task/"hash.json").read_text())
_, official = checked("unwrapped-release-official-zen")
expected = {r["case"]:r["output"] for r in official}
cases = ["random_00","random_01","max_random_00","max_random_01","max_ans_zero_00"]
names = ["profile-large-matched-fft","profile-large-matched-ntt"]
bins = {n:work/"gcc152"/(n+"-znver3") for n in names}
fields = ["headers","allocate","read","multiply","write","lift","roots","top_forward","blocks","top_inverse"]
rows = []
os.sched_setaffinity(0,{4})
with (work/"benchmark.lock").open("a") as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    for c in cases:
        assert hash_file(task/"in"/(c+".in")) == manifest[c+".in"]
    for rep in range(8):
        order = cases.copy()
        random.Random(32941+rep//2).shuffle(order)
        if rep%2: order.reverse()
        for c in order:
            seq = names[::-1] if (rep+cases.index(c))%2 else names
            seed = 32941+rep+97*cases.index(c)
            for name in seq:
                with (task/"in"/(c+".in")).open("rb") as fin, tempfile.TemporaryFile(dir="/tmp") as fout:
                    start = time.monotonic_ns()
                    result = subprocess.run([bins[name]],stdin=fin,stdout=fout,stderr=subprocess.PIPE,check=True,
                                            env=dict(os.environ,LC_FFT_SEED=str(seed),LD_PRELOAD=str(seed_so)),timeout=30)
                    wall_ms = (time.monotonic_ns()-start)/1e6
                    fout.seek(0)
                    assert hashlib.file_digest(fout,"sha256").hexdigest()==expected[c],(name,c)
                parts = list(map(int,result.stderr.split()))
                assert len(parts)==len(fields) and min(parts)>=0 and sum(parts[5:])<=parts[3]
                stages = dict(zip(fields[:5],(ns/1e6 for ns in parts[:5]),strict=True))
                if name.endswith("-fft"):
                    stages.update(zip(fields[5:],(ns/1e6 for ns in parts[5:]),strict=True))
                    stages["recovery_and_other"] = (parts[3]-sum(parts[5:]))/1e6
                else:
                    assert not any(parts[5:])
                rows.append(dict(rep=rep,case=c,program=name,seed=seed,wall_ms=wall_ms,ms=stages))
        print("round",rep+1,"checked",len(rows),flush=True)
assert len(rows)==8*len(cases)*len(names)
medians = {}
for c in cases:
    medians[c] = {}
    for name in names:
        samples = [r for r in rows if r["case"]==c and r["program"]==name]
        medians[c][name] = {f:median(r["ms"][f] for r in samples) for f in list(samples[0]["ms"])}
        medians[c][name]["wall"] = median(r["wall_ms"] for r in samples)
save(here/"large-matched-stages.json",dict(cpu=4,compiler="GCC 15.2.0 znver3",sources={n:hash_file(work/(n+".cpp")) for n in names},
     binaries={n:hash_file(b) for n,b in bins.items()},cases=cases,output_digests={c:expected[c] for c in cases},samples=rows,medians=medians))
for c in cases:
    print(c,[(round(v["allocate"],1),round(v["read"],1),round(v["multiply"],1),round(v["write"],1)) for v in medians[c].values()])
