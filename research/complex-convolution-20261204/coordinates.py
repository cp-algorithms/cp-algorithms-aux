"""Compare every rounded coordinate with a signed integer product packed in GMP."""
from functools import lru_cache
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import gmpy2
import numpy as np
from measure import here,work,catalog,tasks,hash_file

tag=sys.argv[1]
variant=sys.argv[2] if len(sys.argv)>2 else tag+"-direct"
label=variant if len(sys.argv)>2 else tag
packed=variant.endswith("-packed")
p,d=(998244353,1) if tag=="regular" else (1000000007,5)
data=catalog/tasks[tag]
probe=work/"gcc152"/(label+"-gmp-probe")
roots={}
for seed in range(64):
    r=int(subprocess.check_output([probe,"root",str(seed)]))
    assert (r*r+d)%p==0
    roots.setdefault(r,seed)
    if len(roots)==(1 if packed else 2):break
if packed: assert tag=="regular" and set(roots)=={911660635}
else: assert len(roots)==2,roots

@lru_cache(maxsize=4)
def ones(n):
    return gmpy2.mpz.from_bytes(np.ones(n,dtype="<u8").tobytes(),"little")

def pack(a):
    lo=int(a.min())
    return gmpy2.mpz.from_bytes((a-lo).astype("<u8").tobytes(),"little")+lo*ones(len(a))

def unpack(x,n):
    raw=np.frombuffer((x+(ones(n)<<63)).to_bytes(8*n,"little"),dtype="<u8")
    return (raw^np.uint64(1<<63)).view("<i8")

def fold(x):
    a,b,c,d=x.reshape(4,-1)
    return np.concatenate((a+b+c+d,a-b+c-d,a-c,b-d))

cases=["max_random_01","fft_killer_01","max_ans_zero_00","quotient_edges","partial"]
rows=[]
with tempfile.TemporaryDirectory(dir="/tmp") as tmp:
    tmp=Path(tmp)
    for case in cases:
        if case in ("quotient_edges","partial"):
            rng=np.random.default_rng(123998)
            if case=="partial":
                a,b=(rng.integers(0,p,n,dtype=np.int64) for n in (524288,400003))
            else:
                ab=(31348,3943) if tag=="regular" else (18945,2306)
                a,b=(((2*rng.integers(0,g,524288)+1)*p//(2*g)+rng.integers(-3,4,524288))%p for g in ab)
            src=tmp/"generated.in"
            with src.open("w") as f:
                f.write(f"{len(a)} {len(b)}\n")
                a.tofile(f,sep=" ");f.write("\n")
                b.tofile(f,sep=" ");f.write("\n")
            want=tmp/"reference"
            with src.open("rb") as f,want.open("wb") as out:
                subprocess.run([data/"sol/correct"],stdin=f,stdout=out,check=True)
        else:
            src=data/"in"/(case+".in")
            with src.open() as f:
                n,m=map(int,f.readline().split())
                a,b=(np.fromstring(f.readline(),dtype=np.int64,sep=" ") for _ in range(2))
                assert (len(a),len(b))==(n,m)
            want=data/"out"/(case+".out")
        answer=np.fromfile(want,dtype=np.int64,sep=" ")
        need=len(answer); n=(1<<(need-1).bit_length())//2
        raw=tmp/"input"
        with raw.open("wb") as f:
            np.array([len(a),len(b)],dtype="<u4").tofile(f)
            a.astype("<u4").tofile(f);b.astype("<u4").tofile(f)
        for root,seed in roots.items():
            diagnostic=tmp/"diagnostic"
            with raw.open("rb") as f,diagnostic.open("wb") as out:
                subprocess.run([probe,"linear",str(seed)],stdin=f,stdout=out,check=True)
            with diagnostic.open("rb") as f:
                assert int.from_bytes(f.read(4),"little")==root
                lifted=[]
                for source in (a,b):
                    z=np.fromfile(f,dtype="<i4",count=2*n).astype(np.int64).reshape(n,2)
                    residues=(z[:,0]+root*z[:,1])%p
                    assert np.array_equal(residues[:len(source)],source) and not np.any(residues[len(source):])
                    if tag=="regular": assert np.max(np.abs(z[:,1]))<=31348
                    lifted.append((pack(z[:,0]),pack(z[:,1])))
                (l,h),(v,k)=lifted
                ll=l*v; hh=h*k
                real=unpack(ll-d*hh,2*n); imaginary=unpack((l+h)*(v+k)-ll-hh,2*n)
                assert np.array_equal((real[:need]%p+root*(imaginary[:need]%p))%p,answer)
                observed=np.fromfile(f,dtype="<f8",count=4*n).reshape(2*n,2)
                maximum=[]
                expected=[fold(real),fold(imaginary)]
                if packed:
                    er,ei=[v.reshape(4,-1) for v in expected]
                    expected=[np.concatenate((er[0],er[1],er[2]-ei[3],er[2]+ei[3])),
                              np.concatenate((ei[0],ei[1],ei[2]+er[3],ei[2]-er[3]))]
                for lane,exact in enumerate(expected):
                    measured=observed[:,lane]
                    assert np.array_equal(np.rint(measured).astype(np.int64),exact),(case,root,lane)
                    maximum.append(float(np.max(np.abs(measured-exact))))
                assert np.array_equal(np.fromfile(f,dtype="<u4",count=need),answer) and not f.read(1)
            rows.append(dict(case=case,root=root,seed=seed,coordinates=4*n,max_error=maximum))
        print(tag,case,len(rows),flush=True)
with (here/(label+"-coordinates.json")).open("x") as f:
    json.dump(dict(source=hash_file(work/(variant+".cpp")),probe=hash_file(probe),cases=rows),f,indent=2)
