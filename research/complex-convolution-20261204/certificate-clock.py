"""Isolate each exact verifier on the same in-memory official input and answer."""
from pathlib import Path
import fcntl
import json
import os
from statistics import median
import subprocess
import sys
from judge import save
from measure import catalog, hash_file, seed_so, tasks
from prepare import here, store, work

names = ["billion-low-words","billion-extension-64","billion-extension-256"]
names += [f"billion-block-certificate-{w}" for w in (32,64,128)]
names += [f"billion-companion-horner-{w}" for w in (32,64,128,256)]
name = "cubic-certificate-clock"


def generate():
    source = (work / (names[0]+".cpp")).read_text()
    begin = "namespace product_check {"
    end = "\n}\n\nnamespace centered {"
    head = source[:source.index(begin)]
    methods = []
    for i,v in enumerate(names):
        s = (work / (v+".cpp")).read_text()
        start = s.index(begin)
        body = s[start:s.index(end,start)+2]
        namespace = "product_check" if i == 0 else "check_" + str(i)
        head += body.replace(begin,"namespace "+namespace+" {",1) + "\n"
        methods.append(namespace + "::certified<words,words,words>")
    main = (here/"certificate-clock.cpp.in").read_text()
    store(name,head+main.replace("NUM_VARIANTS",str(len(names))).replace("METHODS",",\n".join(methods)))


def timed():
    directory = catalog/tasks["billion"]
    manifest = json.loads((directory/"hash.json").read_bytes())
    binary = work/name
    target = here/"cubic-certificate-times.json"
    assert not target.exists()
    os.sched_setaffinity(0,{4})
    cases = ["fft_killer_07","max_ans_zero_00","max_random_00","max_random_01"]
    raw,medians = {},{}
    with (work/"benchmark.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        for case in cases:
            inp,out = directory/"in"/(case+".in"),directory/"out"/(case+".out")
            assert all(hash_file(p)==manifest[p.name] for p in (inp,out))
            lines=subprocess.check_output([binary,inp,out],text=True).splitlines()
            values=[tuple(map(int,l.split())) for l in lines]
            assert {(r,v) for r,v,t in values if t > 0}=={(r,v) for r in range(24) for v in range(len(names))}
            assert len(values)==24*len(names)
            raw[case]=values
            medians[case]=[median(t for r,i,t in values if i==v)/1e6 for v in range(len(names))]
            print(case, [round(n,3) for n in medians[case]],flush=True)
    save(target,dict(variants=names,cpu=4,compiler=subprocess.check_output(["g++-15","-dumpfullversion"],text=True).strip(),
              source=hash_file(work/(name+".cpp")),binary=hash_file(binary),inputs={c:manifest[c+".in"] for c in cases},
              samples=raw,median_ms=medians,corruptions_per_case=3,entropy="operating system"))


if sys.argv[1:] == ["run"]: timed()
else: generate()
