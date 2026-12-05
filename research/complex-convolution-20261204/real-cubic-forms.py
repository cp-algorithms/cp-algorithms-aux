"""Round short integral linear forms in the observed embedding metric before field projection."""
import itertools
import json
import math
import runpy
import sys
import mpmath as mp
import numpy as np
import sympy as sp
from measure import here,catalog,tasks

tag="regular" if sys.argv[1:]==["regular"] else "billion"
p=998244353 if tag=="regular" else 1000000007
lib=runpy.run_path(str(here/"small-cubic.py"),init_globals={"prime":p})
plans=json.loads((here/("split-real-cubic-"+tag+"-plans.json")).read_text())
mp.mp.dps=70
vectors=np.array([z for z in itertools.product(range(-6,7),repeat=3)
                  if math.gcd(*z)==1 and next(x for x in z if x)>0])
def basis_for(plan):
    tr=sorted(mp.polyroots([1,*plan["poly"]]))
    mat=mp.matrix([[1,t,t*t]for t in tr])
    floats=lambda m:np.array([[float(m[i,j])for j in range(3)]for i in range(3)])
    M=floats(mat);inv=floats(mat**-1)
    def rms(plane):return np.sqrt(((M@np.array([plane["U"],plane["V"]]).T)**2).sum(axis=1)/12)
    sigma=rms(plan["pair"][0])*rms(plan["pair"][1])
    def amp(x):return max(1.,1/x)*(x*x-1)/(2*math.log(x))if abs(x-1)>1.e-8 else 1.
    sigma*=np.array(list(map(amp,plan["magnitudes"])))
    costs=np.sqrt((((vectors@inv)*sigma)**2).sum(axis=1))
    chosen=[]
    for i in np.argsort(costs):
        proposed=chosen+[vectors[i]]
        if np.linalg.matrix_rank(proposed)==len(proposed):chosen=proposed
        if len(chosen)==3:break
    W=np.array(chosen);back=np.array(sp.Matrix(W).inv_mod(p),dtype=np.int64)
    assert np.array_equal(W@back%p,np.eye(3,dtype=np.int64))
    plan=dict(**plan,forms=W.tolist(),back=back.tolist(),forms_risk=float(costs[i]))
    return plan,M,inv

plans=sorted([basis_for(q) for q in plans],key=lambda q:q[0]["forms_risk"])
with (here/("real-cubic-forms-"+tag+"-plans.json")).open("x")as out:json.dump([q[0]for q in plans],out,indent=2)
rows=[];d=catalog/tasks[tag]
for case in ("max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_01"):
    with (d/"in"/(case+".in")).open() as f:
        n,m=map(int,f.readline().split());left,right=[np.fromstring(f.readline(),dtype=np.int64,sep=" ")for _ in range(2)]
    expected=np.append(np.fromfile(d/"out"/(case+".out"),dtype=np.int64,sep=" "),0)
    h=n//2;j=np.arange(n)/n;phase=np.exp(np.pi*1j*j[:h])
    for plan,M,inv in plans[:7]:
        R,S=plan["R"],plan["S"]
        A,B=[lib["encode"](x,t,R,S)for x,t in zip((left,right),plan["pair"])]
        vals=[]
        for vec,mag in zip(M,plan["magnitudes"]):
            scale=np.exp(np.log(mag)*j)
            def pack(z):
                real=(vec@z)*scale
                return (real[:h]+1j*real[h:])*phase
            prod=np.fft.ifft(np.fft.fft(pack(A))*np.fft.fft(pack(B)))/phase
            vals.append(np.concatenate([prod.real,prod.imag])/scale)
        z=np.rint((np.array(plan["forms"])@inv)@vals).astype(np.int64)
        raw=np.array(plan["back"])@(z%p)%p
        ordinary=dict(**plan,shift=0);lo,hi=np.split(lib["project"](ordinary,raw),2)
        i,k,l=plan["wrap"];u,v=(i-S*l)%p,(k-R*l)%p;hi=hi*pow(v,-1,p)%p
        got=np.concatenate([(lo-u*hi)%p,hi])
        rows.append(dict(case=case,poly=plan["poly"],R=R,wrong=int(np.count_nonzero(got!=expected))))
    print(case,[v["wrong"]for v in rows[-7:]],flush=True)
with (here/("real-cubic-forms-"+tag+"-cases.json")).open("x")as out:json.dump(rows,out,indent=2)
