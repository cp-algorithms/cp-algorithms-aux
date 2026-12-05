"""One pinned core, both regular problems, matched inputs and checked output for every launch."""
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import random
import resource
import subprocess
import sys
import time

here=Path.cwd()
job=os.environ["SLURM_JOB_ID"]
model=next(s.split(":",1)[1].strip() for s in Path("/proc/cpuinfo").read_text().splitlines() if s.startswith("model name"))
assert "EPYC 7763" in model and sys.version_info[:3]==(3,10,12)
allowed=sorted(os.sched_getaffinity(0))
os.sched_setaffinity(0,{allowed[0]})
manifest=json.loads(Path("run.json").read_text())
programs=manifest["programs"]
lib=here/"lib"
loader=[str(lib/"ld-linux-x86-64.so.2"),"--inhibit-cache","--library-path",str(lib)]
for name in {p for group in programs.values() for p in group}:
    linked=subprocess.check_output([*loader,"--list",str(here/"bin"/name)],text=True)
    paths=[Path(l.split("=>")[1].split()[0]).resolve() for l in linked.splitlines() if "=>" in l]
    assert paths and all(p.parent==lib for p in paths)

names=[(tag,c) for tag in programs for c in sorted(manifest["cases"][tag])]
assert len(names)==34
samples=[]
for batch in ("first","reverse"):
    for rep in range(4):
        order=names.copy()
        random.Random(124206+rep).shuffle(order)
        if batch=="reverse":order.reverse()
        for tag,c in order:
            case=manifest["cases"][tag][c]
            data=(here/"in"/tag/(c+".in")).read_bytes()
            assert sha256(data).hexdigest()==case["input"]
            variants=programs[tag]
            offset=(rep+names.index((tag,c)))%len(variants)
            seq=variants[offset:]+variants[:offset]
            if batch=="reverse":seq.reverse()
            seed=124206+rep+101*names.index((tag,c))
            for pos,name in enumerate(seq+seq[::-1]):
                with os.fdopen(os.memfd_create("input"),"w+b",0) as a, os.fdopen(os.memfd_create("output"),"w+b",0) as b:
                    assert a.write(data)==len(data)
                    a.seek(0)
                    start_usage=resource.getrusage(resource.RUSAGE_CHILDREN)
                    start=time.monotonic_ns()
                    argv=[*loader,"--preload",str(here/"seed.so"),str(here/"bin"/name)]
                    result=subprocess.run(argv,stdin=a,stdout=b,stderr=subprocess.PIPE,check=True,timeout=15,
                                          env={"LC_ALL":"C","LC_FFT_SEED":str(seed)})
                    wall=(time.monotonic_ns()-start)/1e6
                    used=resource.getrusage(resource.RUSAGE_CHILDREN)
                    b.seek(0)
                    assert not result.stderr and sha256(b.read()).hexdigest()==case["outputs"][name],(c,name)
                samples.append(dict(batch=batch,rep=rep,position=pos,seed=seed,tag=tag,case=c,program=name,wall_ms=wall,
                                    user_ms=(used.ru_utime-start_usage.ru_utime)*1000,sys_ms=(used.ru_stime-start_usage.ru_stime)*1000,
                                    minflt=used.ru_minflt-start_usage.ru_minflt))
    print(batch,len(samples),flush=True)
assert len(samples)==1360
with Path("result-"+job+".json").open("x") as f:
    json.dump(dict(job=job,node=platform.node(),model=model,kernel=platform.release(),cpu=allowed[0],allocated_cpus=allowed,
                   python=platform.python_version(),thp=Path("/sys/kernel/mm/transparent_hugepage/enabled").read_text().strip(),
                   samples=samples),f,separators=(",",":"))
