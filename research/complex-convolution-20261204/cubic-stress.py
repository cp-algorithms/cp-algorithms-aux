"""Compare the unchecked split product and its checked fallback against an independent NTT."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from measure import catalog,tasks,work,here,seed_so,hash_file

p=1000000007
data=catalog/tasks["billion"]
reference=data/"sol/correct"
geometric=sys.argv[1:]==["geometric"]
noise=sys.argv[1:]==["noise"]
release=sys.argv[1:]==["release"]
packed=sys.argv[1:]==["packed"]
blocked=sys.argv[1:]==["blocked"]
tiles=sys.argv[1:]==["tiles"]
low_words=sys.argv[1:] in (["billion-low-words"],["billion-low-words-sequential"],
                           ["billion-low-fixed-size"],["billion-low-fixed-roots"],["billion-half-embedding-inverse"],
                           ["billion-half-static-weights"])
local_low=sys.argv[1:] in (["billion-low-words-inplace"],["billion-low-fold-halves"])
raw=work/("billion-cubic-geometric-control" if geometric else "billion-cubic-split-complex-plain")
checked=work/("billion-cubic-geometric-verified" if geometric else "billion-cubic-split-verified")
checked_source=work/(checked.name+".cpp")
if release:
    checked_source=work/"billion-cubic-split-verified-batched.cpp"
    checked=work/"gcc152/billion-cubic-split-verified-batched-znver3"
if packed:
    raw=work/"billion-packed-cubic-unchecked"
    checked_source=work/"billion-packed-cubic.cpp"
    checked=work/"gcc152/billion-packed-cubic-znver3"
if blocked:
    name="billion-packed-cubic-three-blocks-all"
    raw=work/(name+"-unchecked")
    checked_source=work/(name+".cpp")
    checked=work/"gcc152"/(name+"-znver3")
if tiles:
    raw=work/"billion-packed-cubic-unchecked"
    checked=work/"billion-digit-tiles-inplace"
    checked_source=checked.with_suffix(".cpp")
if low_words:
    name=sys.argv[1]
    raw=work/(name+"-raw")
    checked=work/"gcc152"/(name+"-znver3")
    checked_source=work/(name+".cpp")
if local_low:
    name=sys.argv[1]
    raw=work/"billion-low-words-raw"
    checked=work/name
    checked_source=work/(name+".cpp")
fault=work.parent/"lc-reclaim-20261202/goal22/radix-verified/certificate-seed.so"
n=1<<19
rng=np.random.default_rng(385922)
def operands(case):
    if case=="uniform":
        return [rng.integers(0,p,n) for _ in range(2)]
    if case=="autocorrelation":
        a=rng.integers(0,p,n);return a,a[::-1]
    if case=="one-outlier":
        a,b=np.full(n,840000013),np.full(n,790000017)
        a[3]-=800000011;b[17]-=750000013;return a,b
    if case=="alternating":
        return np.resize([493826137,997531],n),np.resize([926850217,1855903],n)
    if case=="ramp":
        a=np.arange(n,dtype=np.int64)*(p-1)//(n-1);return a,a[::-1]
    if case=="narrow-bands":
        return [(rng.integers(0,p>>18,n)<<18)+rng.integers(0,32,n) for _ in range(2)]
    raise ValueError(case)
def run(exe,path,failing=False,seed=385922):
    env=dict(os.environ,LD_PRELOAD=str(seed_so),LC_FFT_SEED=str(seed))
    if failing:
        env["LD_PRELOAD"]+=":"+str(fault);env["LC_FFT_ENTROPY_FAULT"]="1"
    with path.open("rb") as f:
        out=subprocess.run([exe],stdin=f,capture_output=True,check=True,timeout=60,env=env).stdout
    return np.fromstring(out,dtype=np.int64,sep=" ")

rows=[]
with tempfile.TemporaryDirectory() as d:
    inp=Path(d)/"input"
    for case in ["uniform","autocorrelation","one-outlier","alternating","ramp","narrow-bands"]:
        a,b=operands(case)
        with inp.open("wb") as f:
            f.write(f"{n} {n}\n".encode())
            for v in (a,b):f.write((" ".join(map(str,v.tolist()))+"\n").encode())
        expected=run(reference,inp)
        if noise:
            for mode in ("common","opposite","half"):
                binary=work/("billion-cubic-noise-"+mode+"-control")
                for seed in (385922,723039):
                    candidate=run(binary,inp,seed=seed)
                    assert len(candidate)==len(expected)
                    wrong=int(np.count_nonzero(candidate!=expected))
                    rows.append(dict(case=case,n=n,mode=mode,seed=seed,wrong=wrong,input=hash_file(inp),
                                     reference=sha256(expected.tobytes()).hexdigest(),binary=hash_file(binary),
                                     source=hash_file(work/(binary.name+".cpp"))))
            print(case,[(x["mode"],x["wrong"]) for x in rows[-6:]],flush=True)
            continue
        guesses=run(raw,inp)
        result=run(checked,inp)
        disabled=run(checked,inp,True)
        assert len(expected)==2*n-1==len(guesses)
        assert np.array_equal(result,expected) and np.array_equal(disabled,expected),case
        wrong=int(np.count_nonzero(guesses!=expected))
        rows.append(dict(case=case,n=n,input=hash_file(inp),reference=sha256(expected.tobytes()).hexdigest(),
                         raw_wrong=wrong,checked_wrong=0,entropy_failure_wrong=0))
        print(case,wrong,flush=True)
if noise:
    with (here/"cubic-noise-stress.json").open("x") as out:json.dump(rows,out,indent=2)
    sys.exit()
target="cubic-batched-stress.json" if release else ("cubic-geometric-stress.json" if geometric else "cubic-stress.json")
if packed:target="packed-cubic-stress.json"
if blocked:target="blocked-cubic-stress.json"
if tiles:target="inplace-tiles-stress.json"
if low_words or local_low:target=name+"-stress.json"
with (here/target).open("x") as out:
    json.dump(dict(cases=rows,binaries={x.name:hash_file(x) for x in (raw,checked,reference,fault)},
                   sources={raw.name:hash_file(work/(raw.name+".cpp")),checked.name:hash_file(checked_source)}),out,indent=2)
