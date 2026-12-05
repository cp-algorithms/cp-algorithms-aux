"""Check periodic full-size products against integer formulas on both moduli-998 tasks."""
import argparse
import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from measure import hash_file, here, seed_so, work

p = 998244353
q = np.arange(65537, dtype=np.int64)
x = np.clip(15232*q + 7500, 0, p-1)
def signed_low(v):
    return (v+32768)%65536-32768
r, t = signed_low(-31348*q), signed_low(-3943*q)
real = x - 15232*q + (-q-31348*r-3943*t)//65536
imag = (-3943*r+31348*t)//65536
def extremes(score):
    return [int(x[k+np.argmax(score[k:k+8000])]) for k in (0,24000,54000)]
left, right = extremes(real), extremes(real+imag)
assert max(left)-min(left)>p//2 and max(right)-min(right)>p//2

def write_input(path,n):
    with path.open("wb") as f:
        f.write(f"{n} {n}\n".encode())
        for values in [left,right]:
            period=(" ".join(map(str,values))+" ").encode()
            batch=period*8192
            count,tail=divmod(n,len(values))
            for _ in range(count//8192):f.write(batch)
            f.write(period*(count%8192))
            f.write((" ".join(map(str,values[:tail]))+"\n").encode())

def compare(path,n):
    actual=np.fromfile(path,dtype=np.int64,sep=" ")
    assert len(actual)==2*n-1
    wrong=0
    first=None
    for start in range(0,len(actual),65536):
        k=np.arange(start,min(start+65536,len(actual)),dtype=np.int64)
        lo,hi=np.maximum(0,k-n+1),np.minimum(n-1,k)
        expected=np.zeros_like(k)
        for j,a in enumerate(left):
            count=(hi-j)//3-(lo-1-j)//3
            weight=a*np.asarray(right)[(k-j)%3]%p
            expected+=count*weight
        errors=np.flatnonzero(actual[k]!=expected%p)
        if len(errors) and first is None:
            i=errors[0]
            first=[int(k[i]),int(expected[i]%p),int(actual[k[i]])]
        wrong+=len(errors)
    return int(wrong),first

programs={"regular":("regular-bounded-packed","regular-gaussian-words"),
          "large":("large-centered-short","large-gaussian-words")}
parser=argparse.ArgumentParser()
mode=parser.add_mutually_exclusive_group()
mode.add_argument("--centered",action="store_true")
mode.add_argument("--single-carry",action="store_true")
args=parser.parse_args()
destination="gaussian-word-stress.json"
if args.centered:
    programs={"regular":("regular-bounded-packed","regular-gaussian-words-centered"),
              "large":("large-centered-short","large-gaussian-words-oriented","large-gaussian-words-centered")}
    destination="gaussian-word-centered-stress.json"
if args.single_carry:
    programs={"regular":("regular-bounded-packed","regular-gaussian-carry"),
              "large":("large-centered-short","large-gaussian-carry")}
    destination="gaussian-single-carry-stress.json"
rows=[]
with tempfile.TemporaryDirectory(dir="/tmp") as tmp:
    inp,out=Path(tmp)/"input",Path(tmp)/"output"
    for task,n in [("regular",2**19),("large",2**24)]:
        write_input(inp,n)
        input_sha=hash_file(inp)
        for name in programs[task]:
            with inp.open("rb") as src,out.open("wb") as dest:
                subprocess.run([work/name],stdin=src,stdout=dest,check=True,timeout=60,
                               env=dict(os.environ,LD_PRELOAD=str(seed_so),LC_FFT_SEED="69811"))
            wrong,first=compare(out,n)
            if name==programs[task][0]:assert wrong==0,(name,first)
            rows.append(dict(name=name,binary=hash_file(work/name),source=hash_file(work/(name+".cpp")),
                             n=n,coefficients=2*n-1,wrong=wrong,first_error=first,input=input_sha))
            print(name,wrong,first,flush=True)
with (here/destination).open("x") as f:
    json.dump(dict(left=left,right=right,cases=rows),f,indent=2)
