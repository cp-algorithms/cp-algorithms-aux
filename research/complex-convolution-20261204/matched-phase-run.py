"""Time the five program stages on identical resident inputs and fresh output files."""
import argparse
import fcntl
from hashlib import sha256
import json
import os
import random
from statistics import median
import subprocess
import time
from measure import here,work,catalog,tasks,hash_file,seed_so

data=catalog/tasks["regular"]
manifest=json.loads((data/"hash.json").read_bytes())
parser=argparse.ArgumentParser()
parser.add_argument("--short",action="store_true")
args=parser.parse_args()
reference="regular-short-headtohead-first" if args.short else "bounded-regular-maxima"
prior=[json.loads(line) for line in (here/(reference+".jsonl")).read_text().splitlines()[1:]]
cases=sorted({r["case"] for r in prior})
assert len(cases)==(4 if args.short else 17)
names=["profile-998-short-words" if args.short else "profile-998-fft","profile-998-ntt"]
expected={}
for c in cases:
    values={r["output"] for r in prior if r["case"]==c and r["variant"]=="regular-bounded-packed"}
    assert len(values)==1
    expected[c]=values.pop()
fields="headers allocate read multiply write".split()
samples=[]
bins={n:(work/n if args.short else work/"gcc152"/(n+"-znver3")) for n in names}
os.sched_setaffinity(0,{4})
with (work/"benchmark.lock").open("a") as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    for rep in range(8):
        order=cases.copy()
        random.Random(rep+77322).shuffle(order)
        for c in order:
            path=data/"in"/(c+".in");raw=path.read_bytes()
            assert sha256(raw).hexdigest()==manifest[path.name]
            cmdorder=names[::-1] if (rep+cases.index(c))%2 else names
            for name in cmdorder:
                with os.fdopen(os.memfd_create("in"),"w+b",0) as inp,os.fdopen(os.memfd_create("out"),"w+b",0) as out:
                    inp.write(raw); inp.seek(0)
                    start=time.monotonic_ns()
                    run=subprocess.run([bins[name]],stdin=inp,stdout=out,stderr=subprocess.PIPE,check=True,
                                       env=dict(os.environ,LD_PRELOAD=str(seed_so),LC_FFT_SEED=str(77122+rep)),timeout=10)
                    wall=(time.monotonic_ns()-start)/1e6
                    out.seek(0); assert sha256(out.read()).hexdigest()==expected[c],(name,c)
                stages=list(map(int,run.stderr.split()))
                assert len(stages)==len(fields) and min(stages)>=0
                samples.append(dict(name=name,case=c,rep=rep,wall_ms=wall,
                                    steps_ms={k:v/1e6 for k,v in zip(fields,stages)}))
assert len(samples)==8*len(names)*len(cases)
report=dict(cpus=[4],binaries={k:hash_file(v) for k,v in bins.items()},sources={n:hash_file(work/(n+".cpp")) for n in names},
            inputs=len(cases),cases=cases,samples=samples)
destination="matched-998-short-stages.json" if args.short else "matched-998-stages.json"
with (here/destination).open("x") as f:json.dump(report,f,separators=(",",":"))
for c in (cases if args.short else ["max_random_00","max_random_01","max_ans_zero_00","fft_killer_00"]):
    for n in names:
        rows=[r for r in samples if r["case"]==c and r["name"]==n]
        print(c,n,*[round(median(r["steps_ms"][k] for r in rows),3) for k in fields],flush=True)
