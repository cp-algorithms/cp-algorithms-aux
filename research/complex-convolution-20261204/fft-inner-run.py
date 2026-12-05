"""Time fresh complete processes and check both the calibrated program and its FFT phase mix."""
import fcntl
import hashlib
import json
import os
import random
import subprocess
import sys
import tempfile
import time
from statistics import median
from judge import checked, save
from measure import catalog, hash_file, here, seed_so, tasks, work

tag = sys.argv[1]
program, logfile, phases = {
    "regular":("regular-bounded-packed","regular-bounded-packed-official-znver3",{0,2,4,6}),
    "billion":("billion-low-words","low-words-official-zen",{2,8,9}),
    "large":("large-unwrapped-release-input","unwrapped-release-official-zen",{0,1})
}[tag]
probe=tag+"-inner-clocks"
bins={n:work/"gcc152"/(n+"-znver3") for n in (program,probe)}
_, verified=checked(logfile)
expected={r["case"]:r["output"] for r in verified if r["variant"]==program}
task=catalog/tasks[tag]
official=json.loads((task/"hash.json").read_bytes())
cases=["max_random_00","max_random_01","max_ans_zero_00","fft_killer_07"]
rows=[]
os.sched_setaffinity(0,{4})
with (work/"benchmark.lock").open("a") as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    for c in cases: assert hash_file(task/"in"/(c+".in"))==official[c+".in"] and c in expected
    for rep in range(6):
        order=cases.copy()
        random.Random(71943+rep//2).shuffle(order)
        if rep%2:order.reverse()
        for c in order:
            seed=71943+97*cases.index(c)+rep
            for name in ((program,probe) if (rep+cases.index(c))%2 else (probe,program)):
                with (task/"in"/(c+".in")).open("rb") as fin,tempfile.TemporaryFile(dir="/tmp") as fout:
                    start=time.monotonic_ns()
                    child=subprocess.Popen([bins[name]],stdin=fin,stdout=fout,stderr=subprocess.PIPE,
                                           env=dict(os.environ,LC_FFT_SEED=str(seed),LD_PRELOAD=str(seed_so)))
                    _,status,usage=os.wait4(child.pid,0)
                    wall=(time.monotonic_ns()-start)/1e6
                    child.returncode=os.waitstatus_to_exitcode(status)
                    stderr=child.stderr.read();child.stderr.close()
                    assert child.returncode==0,(name,c,child.returncode,stderr[:500])
                    fout.seek(0)
                    assert hashlib.file_digest(fout,"sha256").hexdigest()==expected[c],(name,c)
                stages={}
                for line in stderr.splitlines():
                    p,f,d,inv,*ns=map(int,line.split())
                    assert len(ns)==3 and p not in stages and min(ns)>0
                    assert (f,d,inv)==((64,64,64) if tag=="large" else (2,1,1))
                    stages[p]=[n/1e6 for n in ns]
                assert set(stages)==(phases if name==probe else set())
                rows.append(dict(case=c,program=name,rep=rep,seed=seed,wall_ms=wall,user_ms=1000*usage.ru_utime,
                                 sys_ms=1000*usage.ru_stime,phases_ms=stages))
        print(tag,rep+1,len(rows),flush=True)
assert len(rows)==48
summary={}
for c in cases:
    values=[r for r in rows if r["case"]==c and r["program"]==probe]
    totals=[[sum(st[k] for st in row["phases_ms"].values())for k in range(3)] for row in values]
    summary[c]=dict(stages_ms=[median(v[k] for v in totals) for k in range(3)],
                    wall_ms={v:median(r["wall_ms"] for r in rows if r["case"]==c and r["program"]==v) for v in bins})
save(here/(tag+"-inner-stages.json"),dict(cases=cases,cpu=4,steps=["both forwards","fused leaf product","inverse"],
     binaries={n:hash_file(b)for n,b in bins.items()},sources={n:hash_file(work/(n+".cpp"))for n in bins},
     samples=rows,medians=summary))
print(tag,[(c,[round(t,2)for t in summary[c]["stages_ms"]])for c in cases])
