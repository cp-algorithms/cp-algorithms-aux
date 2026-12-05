"""Check the tentative output even if a numerical experiment falls back, and time both paths."""
import fcntl
from hashlib import sha256
import json
import os
import random
from statistics import median
import subprocess
from time import monotonic_ns
from measure import here,work,catalog,tasks,hash_file,seed_so

data=catalog/tasks["billion"]
prior=[json.loads(l) for l in (here/"billion-bounded-official-znver3.jsonl").read_text().splitlines()[1:]]
expected={r["case"]:r["output"] for r in prior}
meta=json.loads((data/"hash.json").read_bytes())
names=["billion-bounded","billion-cubic-control","billion-cubic-checked"]
cases=["max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_01","fft_killer_03",
       "fft_killer_05","fft_killer_07","fft_killer_09"]
os.sched_setaffinity(0,{4})
samples=[]
with (work/"benchmark.lock").open("a") as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    for rep in range(8):
        order=cases.copy();random.Random(28181+rep//2).shuffle(order)
        if rep%2:order.reverse()
        for case in order:
            src=data/"in"/(case+".in");assert hash_file(src)==meta[src.name]
            j=(rep//2+cases.index(case))%len(names)
            programs=names[j:]+names[:j]
            if rep%2:programs.reverse()
            for name in programs:
                with src.open("rb") as inp, os.fdopen(os.memfd_create("out"),"w+b",0) as out:
                    start=monotonic_ns()
                    run=subprocess.run([work/name],stdin=inp,stdout=out,stderr=subprocess.PIPE,check=True,timeout=20,
                                       env=dict(os.environ,LD_PRELOAD=str(seed_so),LC_FFT_SEED=str(rep+221002)))
                    wall=(monotonic_ns()-start)/1e6;out.seek(0);raw=out.read()
                ok=sha256(raw).hexdigest()==expected[case]
                if name!="billion-cubic-control":assert ok,(case,name)
                samples.append(dict(case=case,variant=name,rep=rep,ms=wall,exact_output=ok))
        print(rep,flush=True)
for case in cases:
    print(case,[(n,round(median(s["ms"] for s in samples if s["case"]==case and s["variant"]==n),2),
                 sum(s["exact_output"] for s in samples if s["case"]==case and s["variant"]==n)) for n in names])
with (here/"cubic-cpp-cost.json").open("x") as f:
    json.dump(dict(sources={n:hash_file(work/(n+".cpp"))for n in names},binaries={n:hash_file(work/n)for n in names},samples=samples),f)
