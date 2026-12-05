"""Measure arithmetic CPU time on the nine maximum inputs using the general transform."""
import fcntl
import json
import os
import random
import subprocess
from hashlib import sha256
from statistics import median
from measure import here,work,catalog,tasks,hash_file,seed_so

data=catalog/tasks["billion"]
manifest=json.loads((data/"hash.json").read_bytes())
expected={v["case"]:v["output"] for v in map(json.loads,(here/"cubic-split-gcc152-official.jsonl").read_text().splitlines()[1:])}
programs=["billion-bounded","billion-cubic-split-verified-batched","billion-cubic-geometric-verified"]
cases=["max_random_00","max_random_01","max_ans_zero_00"]+[f"fft_killer_{i:02d}"for i in [0,1,3,5,7,9]]
labels=("lift","transforms","interpolate","check","ordinary_transforms","arithmetic")
rows=[]
os.sched_setaffinity(0,{4})
with (work/"benchmark.lock").open("a") as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    for rep in range(8):
        order=cases.copy();random.Random(31991+rep//2).shuffle(order)
        if rep%2:order.reverse()
        for case in order:
            path=data/"in"/(case+".in");raw=path.read_bytes()
            assert sha256(raw).hexdigest()==manifest[path.name]
            offset=(rep//2+cases.index(case))%len(programs)
            seq=programs[offset:]+programs[:offset]
            if rep%2:seq.reverse()
            for name in seq:
                with os.fdopen(os.memfd_create("input"),"w+b",0) as inp,os.fdopen(os.memfd_create("answer"),"w+b",0) as out:
                    inp.write(raw);inp.seek(0)
                    run=subprocess.run([work/(name+"-stage-cost")],stdin=inp,stdout=out,stderr=subprocess.PIPE,check=True,
                                       env=dict(os.environ,LD_PRELOAD=str(seed_so),LC_FFT_SEED=str(31991+rep)))
                    out.seek(0);assert sha256(out.read()).hexdigest()==expected[case]
                accepted,*timings=map(int,run.stderr.split())
                assert len(timings)==len(labels) and all(t>=0 for t in timings)
                rows.append(dict(case=case,rep=rep,program=name,accepted=accepted,ns=dict(zip(labels,timings))))
        print(rep,flush=True)
report=dict(cases=cases,cpu=4,samples=rows,sources={n:hash_file(work/(n+"-stage-cost.cpp")) for n in programs},
            binaries={n:hash_file(work/(n+"-stage-cost"))for n in programs})
with (here/"cubic-stage-cost.json").open("x")as out:json.dump(report,out,separators=(",",":"))
for case in cases[:4]:
    for n in programs:
        group=[r for r in rows if r["case"]==case and r["program"]==n]
        print(case,n,[round(median(r["ns"][k] for r in group)/1e6,2) for k in labels])
