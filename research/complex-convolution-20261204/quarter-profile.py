"""Separate the four Gaussian products from lifting and reconstruction in the 21 ms FFT."""
import fcntl
import hashlib
import json
import os
import random
from statistics import median
import subprocess
import sys

from measure import catalog, hash_file, here, seed_so, tasks, work
from prepare import store
from quarters import once

fft = "profile-998-quarters"
ntt = "profile-998-ntt"
common = ["headers", "allocate", "read"]
phases = [0, 4, 2, 6]
parts = [k for phase in phases for k in ("prepare"+str(phase), "transform"+str(phase))]
fields = {fft: common + parts + ["reconstruct", "write"], ntt: common + ["multiply", "write"]}
if sys.argv[1:] == ["build"]:
    source = (work / "profile-998-fft.cpp").read_text()
    source = once(source, "long long samples[6];", "long long samples[14];")
    start = source.index("namespace packed_fft {")
    head, body = source[:start], source[start:]
    for phase in phases:
        call = f"    multiply_quarter<{phase}>(x,y);"
        body = once(body, call, "    measured::mark();\n"+call+"\n    measured::mark();")
    store(fft, head+body)
    sys.exit()

data = catalog / tasks["regular"]
manifest = json.loads((data / "hash.json").read_bytes())
verified = [json.loads(line) for line in (here / "regular-bounded-packed-official-znver3.jsonl").read_text().splitlines()[1:]]
expected = {row["case"]:row["output"] for row in verified}
cases = ["max_random_00", "max_random_01", "max_ans_zero_00"] + [f"fft_killer_{i:02d}" for i in (0,1,3,5,7,9)]
bins = {v:work/"gcc152"/(v+"-znver3") for v in fields}
samples = []
os.sched_setaffinity(0,{4})
with (work/"benchmark.lock").open("a") as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    for rep in range(8):
        order = cases.copy()
        random.Random(3942+rep//2).shuffle(order)
        if rep%2:order.reverse()
        for i,case in enumerate(order):
            path = data/"in"/(case+".in")
            raw = path.read_bytes()
            assert hashlib.sha256(raw).hexdigest()==manifest[path.name]
            for name in ([fft,ntt] if (cases.index(case)+rep)%2 else [ntt,fft]):
                with os.fdopen(os.memfd_create("input"),"w+b",0) as inp, os.fdopen(os.memfd_create("output"),"w+b",0) as out:
                    inp.write(raw)
                    inp.seek(0)
                    result = subprocess.run([bins[name]],stdin=inp,stdout=out,stderr=subprocess.PIPE,check=True,
                                            env=dict(os.environ,LD_PRELOAD=str(seed_so),LC_FFT_SEED=str(3942+rep)),timeout=10)
                    out.seek(0)
                    assert hashlib.file_digest(out,"sha256").hexdigest()==expected[case]
                values = list(map(int,result.stderr.split()))
                assert len(values)==len(fields[name]) and min(values)>=0
                samples.append(dict(case=case,name=name,rep=rep,ms=dict(zip(fields[name],(v/1e6 for v in values)))))
with (here/"quarter-profile.json").open("x") as f:
    json.dump(dict(cpu=4,cases=cases,compiler="15.2.0",seeds=list(range(3942,3950)),
                   sources={n:hash_file(work/(n+".cpp")) for n in fields},
                   binaries={n:hash_file(exe) for n,exe in bins.items()},samples=samples),f,separators=(",",":"))
for case in cases:
    results = [r["ms"] for r in samples if r["case"]==case and r["name"]==fft]
    fft_time = median(sum(row["transform"+str(k)] for k in phases) for row in results)
    overhead = median(row["reconstruct"]+sum(row["prepare"+str(k)] for k in phases) for row in results)
    rival = median(r["ms"]["multiply"] for r in samples if r["case"]==case and r["name"]==ntt)
    print(case, *(round(x,3) for x in (fft_time,overhead,rival)))
