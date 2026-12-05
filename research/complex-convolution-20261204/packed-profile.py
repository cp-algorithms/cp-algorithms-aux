"""Measure the record FFT's cubic stages and full decimal I/O on its limiting inputs."""
import fcntl
import json
import os
import random
import subprocess
import sys
from hashlib import sha256

from measure import catalog, hash_file, here, seed_so, tasks, work
from prepare import store
from quarters import once

half_compare="--half-compare" in sys.argv[1:]
low_words="--low-words" in sys.argv[1:] or half_compare
action=[arg for arg in sys.argv[1:] if arg not in ("--low-words","--half-compare")]
name="billion-half-embedding-inverse" if half_compare else ("billion-low-words" if low_words else "billion-packed-cubic")
profile=name+"-profile"
stages=["read","lift","transforms","interpolate","verify","other_arithmetic","write"]
if action==["prepare"]:
    s=((work if half_compare else here)/(name+".cpp")).read_text()
    clock="""
namespace profile {
    long long elapsed[7]{};
    int accepted=-1;
    long long now() {
        timespec value;
        clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&value);
        return value.tv_sec*1000000000LL+value.tv_nsec;
    }
    void add(int stage,long long& start) {
        long long end=now();
        elapsed[stage]+=end-start;
        start=end;
    }
}
"""
    start=s.index("namespace cubic_fft {")
    head,s=s[:start],s[start:]
    first="    phasevector<2> l(0),m(0);" if low_words else "    Words answer(2*n);"
    s=once(s,first,"    long long part=profile::now();\n"+first)
    for call in ["product(l,m);","product(x,y);","product(z,w);"]:
        s=once(s,call,"profile::add(1,part);"+call+"profile::add(2,part);")
    s=once(s,"if(!product_check::certified(a,b,answer)) return false;",
           """profile::add(3,part);
    profile::accepted=product_check::certified(a,b,answer);
    profile::add(4,part);
    if(!profile::accepted)return false;""")
    s=once(s,"    polynomial a,b;","    long long stage=profile::now();\n    polynomial a,b;")
    s=once(s,"    read(b);\n    if (!centered", "    read(b);profile::add(0,stage);\n    if (!centered")
    pos=s.index("    constexpr size_t block",s.index("bool dense_words("))
    s=s[:pos]+"""    profile::add(5,stage);
    for(int j=1;j<=4;++j)profile::elapsed[5]-=profile::elapsed[j];
"""+s[pos:]
    s=once(s,"    return true;\n}\n\nusing base=", r"""    out.flush();profile::add(6,stage);
    std::fprintf(stderr,"%d",profile::accepted);
    for(auto v:profile::elapsed)std::fprintf(stderr," %lld",v);
    std::fputc('\n',stderr);
    return true;
}

using base=""")
    store(profile,head+clock+s)
    sys.exit()
assert action==["run"]
data=catalog/tasks["billion"]
official=json.loads((data/"hash.json").read_bytes())
log=(here/("half-embedding-official-zen.jsonl" if half_compare else ("low-words-official-zen.jsonl" if low_words else "packed-cubic-official-zen.jsonl"))).read_text().splitlines()
expected={r["case"]:r["output"] for r in map(json.loads,log[1:]) if r["variant"]==name}
cases=["max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_07","fft_killer_09"]
variants=["billion-low-words",name] if half_compare else [name]
executables={v:work/"gcc152"/(v+"-profile-znver3") for v in variants}
rows=[]
os.sched_setaffinity(0,{4})
with (work/"benchmark.lock").open("a") as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    for rep in range(8):
        order=cases.copy()
        random.Random(44317+rep//2).shuffle(order)
        if rep%2:order.reverse()
        for index,c in enumerate(order):
            inp=data/"in"/(c+".in")
            raw=inp.read_bytes()
            assert sha256(raw).hexdigest()==official[inp.name]
            sequence=variants[::-1] if (rep+index)%2 else variants
            for v in sequence:
                with os.fdopen(os.memfd_create("input"),"w+b",0) as fin,os.fdopen(os.memfd_create("answer"),"w+b",0) as fout:
                    fin.write(raw);fin.seek(0)
                    out=subprocess.run([executables[v]],stdin=fin,stdout=fout,stderr=subprocess.PIPE,check=True,
                                       env=dict(os.environ,LD_PRELOAD=str(seed_so),LC_FFT_SEED=str(44317+rep)))
                    fout.seek(0)
                    assert sha256(fout.read()).hexdigest()==expected[c]
                    accepted,*parts=map(int,out.stderr.split())
                    assert len(parts)==len(stages) and min(parts)>=0
                    row=dict(case=c,rep=rep,accepted=accepted,ns=dict(zip(stages,parts,strict=True)))
                    if half_compare:row["variant"]=v
                    rows.append(row)
target=here/("low-words-stage-profile.json" if low_words else "packed-stage-profile.json")
if half_compare:target=here/"half-embedding-stage-comparison.json"
with target.open("x") as f:
    meta=dict(original=hash_file((work if half_compare else here)/(name+".cpp")),source=hash_file(work/(profile+".cpp")),
              binary=hash_file(executables[name]),cpu=4,cases=cases,samples=rows)
    if half_compare:meta["paired_binaries"]={v:hash_file(exe) for v,exe in executables.items()}
    json.dump(meta,f,indent=2)
print(len(rows),"verified stage profiles",flush=True)
