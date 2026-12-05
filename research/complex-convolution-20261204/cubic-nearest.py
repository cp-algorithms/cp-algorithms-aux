"""Decode in the metric of the real and complex embeddings, measuring errors against the field."""
import itertools
import json
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
import mpmath as mp
import numpy as np
from measure import here,work,catalog,tasks
lib=runpy.run_path(str(here/"small-cubic.py"))
mp.mp.dps=75
def geometry(plan):
    roots=mp.polyroots([1,*plan["poly"]]);tr=next(t for t in roots if not mp.im(t));tc=next(t for t in roots if mp.im(t)>0)
    mat=mp.matrix([[1,tr,tr*tr],[1,tc.real,(tc*tc).real],[0,tc.imag,(tc*tc).imag]])
    A,B=plan["pair"];sh=plan["shift"]
    def amp(z):
        v=abs(z+sh)
        return max(1,1/v)*(v*v-1)/(2*mp.log(v)) if v!=1 else 1
    rs=A["rms"][0]*B["rms"][0]*amp(tr);cs=A["rms"][1]*B["rms"][1]*amp(tc)
    inv=mat**-1; metric=mat.T*mp.diag([1,2*(rs/cs)**2,2*(rs/cs)**2])*mat
    array=lambda m:np.array([[float(m[i,j])for j in range(3)]for i in range(3)])
    return array(inv),array(metric/metric[0,0])
def nearest(plan,raw,metric):
    integers=np.rint(raw).astype(np.int64)
    fraction=raw-integers
    initial=np.zeros(raw.shape[1],dtype=np.uint8)
    parity=bool(plan.get("rules",[]))
    if parity:initial=(integers[0]^integers[1]^integers[2])&1
    candidates=[np.array(v,dtype=int) for v in itertools.product(range(-2,3),repeat=3) if any(v)]
    # Only vectors whose bisector intersects the coordinate-rounding cube
    # can ever beat the zero correction. In the odd parity class compare
    # against the better of the two unit moves in the first direction.
    allowed={}
    for syndrome in range(1+int(parity)):
        moves=[]
        for v in candidates:
            if parity and sum(v)%2!=syndrome:continue
            mv=metric@v;length=v@mv
            if length<=np.abs(mv).sum()+(metric[0,0] if syndrome else 0)+1e-12:moves.append((v,mv,length))
        allowed[syndrome]=moves
    bound=min(l/(2*np.abs(mv).sum()) for _,mv,l in allowed[0])
    suspect=np.max(np.abs(fraction),axis=0)>=bound
    if parity:suspect|=initial!=0
    ids=np.flatnonzero(suspect)
    best=np.zeros((3,len(ids)),dtype=int);cost=np.where(initial[ids]==0,0.,np.inf)
    for syn,moves in allowed.items():
        for v,mv,length in moves:
            change=length-2*(mv@fraction[:,ids])
            keep=(initial[ids]==syn)&(change<cost)
            best[:,keep]=v[:,None];cost[keep]=change[keep]
    integers[:,ids]+=best
    return integers,dict(eligible=len(ids),changed=int(np.count_nonzero(np.any(best!=0,axis=0))),
                         moves=[len(x)for x in allowed.values()],bound=bound)
if __name__=="__main__":
    plans=[("cubic",json.loads((here/"small-cubic-plans.json").read_bytes())[0]),
           ("parity",json.loads((here/"cubic-local-plans.json").read_bytes())[2])]
    rows=[]
    for label,plan in plans:
        inv,H=geometry(plan)
        for case in ["max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_01"]:
            a,b,ans=lib["inputs"](case);h=len(a)
            with tempfile.TemporaryDirectory(dir="/tmp")as td:
                cap=Path(td)/"trace";src=catalog/tasks["billion"]/"in"/(case+".in")
                with src.open("rb")as f:subprocess.run([work/("billion-"+label+"-trace")],stdin=f,stdout=subprocess.DEVNULL,
                                                        env=dict(os.environ,CUBIC_TRACE=str(cap)),check=True)
                e=np.fromfile(cap,dtype=np.float64).reshape(-1,3,4).transpose(1,0,2).reshape(3,h)
            raw=inv@e
            for style,metric in [("embedding",H),("equal",np.eye(3))]:
                if style=="equal" and label=="cubic":continue
                fixed,stats=nearest(plan,raw,metric)
                a=lib["project"](plan,fixed);bad=int(np.count_nonzero(a[:-1]!=ans))+int(a[-1]!=0)
                row=dict(label=label,case=case,metric=style,wrong=bad,**stats);rows.append(row);print(row,flush=True)
    with (here/"cubic-nearest.json").open("x")as f:json.dump(rows,f,indent=2)
