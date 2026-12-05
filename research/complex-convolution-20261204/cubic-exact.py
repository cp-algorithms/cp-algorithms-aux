"""Compare native embedding values and recovered coordinates with three exact integer polynomials."""
from functools import lru_cache
import json
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
import gmpy2
import numpy as np
from measure import here,work,catalog,tasks,hash_file
lib=runpy.run_path(str(here/"small-cubic.py"))
decoder=runpy.run_path(str(here/"cubic-local-check.py"))
@lru_cache(maxsize=2)
def ones(n):return gmpy2.mpz.from_bytes(np.ones(n,dtype="<u8").tobytes(),"little")
def pack(a):
    lo=int(a.min())
    return gmpy2.mpz.from_bytes((a-lo).astype("<u8").tobytes(),"little")+lo*ones(len(a))
def unpack(v,n):
    raw=np.frombuffer((v+(ones(n)<<63)).to_bytes(8*n,"little"),dtype="<u8")
    return (raw^np.uint64(1<<63)).view("<i8")
plans=[("cubic",json.loads((here/"small-cubic-plans.json").read_bytes())[0]),
       ("parity",json.loads((here/"cubic-local-plans.json").read_bytes())[2])]
rows=[]
for case in ["max_random_01","fft_killer_00"]:
    a,b,expected=lib["inputs"](case);h=len(a)
    for label,plan in plans:
        A,B=[lib["encode"](x,d,plan["R"],plan["S"]) for x,d in zip((a,b),plan["pair"])]
        f,g=[list(map(pack,v))for v in (A,B)]
        q=[f[i]*g[i]for i in range(3)]
        def cross(i,j):return (f[i]+f[j])*(g[i]+g[j])-q[i]-q[j]
        terms=[q[0],cross(0,1),q[1]+cross(0,2),cross(1,2),q[2]]
        bounds=[0]*5
        for i in range(3):
            for j in range(3):bounds[i+j]+=h*int(np.abs(A[i]).max())*int(np.abs(B[j]).max())
        ca,cb,cc=plan["poly"]
        for i in [4,3]:
            for j,k in [(1,ca),(2,cb),(3,cc)]:
                terms[i-j]-=k*terms[i];bounds[i-j]+=abs(k)*bounds[i]
        assert max(bounds)<2**63
        v=[unpack(z,2*h)for z in terms[:3]]
        assert bounds[0]+abs(cc)*bounds[2]<2**63
        assert bounds[1]+bounds[0]+abs(cb)*bounds[2]<2**63
        assert bounds[2]+bounds[1]+abs(ca)*bounds[2]<2**63
        exact=np.array([v[0][:h]-cc*v[2][h:],v[1][:h]+v[0][h:]-cb*v[2][h:],v[2][:h]+v[1][h:]-ca*v[2][h:]])
        assert plan["shift"]==0 and np.array_equal(lib["project"](plan,exact),np.append(expected,0))
        if label=="parity":assert not np.any((exact[0]^exact[1]^exact[2])&1)
        with tempfile.TemporaryDirectory(dir="/tmp") as td:
            capture=Path(td)/"trace"
            exe=work/("billion-"+label+"-trace")
            src=catalog/tasks["billion"]/"in"/(case+".in")
            with src.open("rb") as inp:
                run=subprocess.run([exe],stdin=inp,capture_output=True,env=dict(os.environ,CUBIC_TRACE=str(capture)),check=True)
            actual=np.fromstring(run.stdout,dtype=np.int64,sep=" ")
            emb=np.fromfile(capture,dtype=np.float64).reshape(-1,3,4).transpose(1,0,2).reshape(3,h)
        # long double separates the FFT error from the inverse matrix multiply.
        import mpmath as mp
        mp.mp.dps=64
        rs=mp.polyroots([1,*plan["poly"]]);tr=next(x for x in rs if not mp.im(x));tc=next(x for x in rs if mp.im(x)>0)
        mat=mp.matrix([[1,tr,tr*tr],[1,tc.real,(tc*tc).real],[0,tc.imag,(tc*tc).imag]])
        matrix=lambda m:np.array([[np.longdouble(str(m[i,j])) for j in range(3)]for i in range(3)])
        real=matrix(mat)*np.longdouble(1)
        exact_emb=real@exact.astype(np.longdouble)
        raw=matrix(mat**-1)@emb.astype(np.longdouble)
        raw64=np.asarray(plan["inverse"])@emb
        def incorrect(output):return int(np.count_nonzero(output[:-1]!=expected))+int(output[-1]!=0)
        modes={}
        for name,obs in [("native_embeddings_double_matrix",raw64),("native_embeddings_long_double_matrix",raw)]:
            rounded=np.rint(obs).astype(np.int64)
            if label=="parity":fixed,flagged=decoder["correct"](plan,obs)
            else:fixed,flagged=rounded,0
            modes[name]=dict(wrong_coordinates=np.count_nonzero(rounded!=exact,axis=1).tolist(),
                             wrong_after=np.count_nonzero(fixed!=exact,axis=1).tolist(),flagged=flagged,
                             wrong_field=incorrect(lib["project"](plan,fixed)),
                             maximum_error=np.max(np.abs(obs-exact),axis=1).astype(float).tolist())
        row=dict(case=case,plan=label,n=h,source=hash_file(work/("billion-"+label+"-control.cpp")),
                 probe=hash_file(exe),actual_cpp_errors=int(np.count_nonzero(actual!=expected)),
                 max_embedding_error=np.max(np.abs(emb-exact_emb),axis=1).astype(float).tolist(),modes=modes)
        print(row,flush=True);rows.append(row)
with (here/"cubic-exact.json").open("x") as f:json.dump(rows,f,indent=2)
