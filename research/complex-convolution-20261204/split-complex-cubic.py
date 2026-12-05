"""Use two finite roots separately even when the number field has only one real root."""
import itertools
import json
import runpy
import sys
import numpy as np
import sympy as sp
from measure import here,catalog,tasks

tag="regular" if sys.argv[1:]==["regular"] else "billion"
p=998244353 if tag=="regular" else 1000000007
lib=runpy.run_path(str(here/"small-cubic.py"),init_globals={"prime":p})
t=sp.Symbol("t");plans=[]
for a,b,c in itertools.product([0,1],range(-5,6),range(-5,6)):
    discr=a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c
    if not -600<=discr<0 or not c or a==0 and c>0:continue
    if any(k**3+a*k*k+b*k+c==0 for k in range(-7,8)):continue
    roots=sp.Poly(t**3+a*t*t+b*t+c,t,modulus=p).ground_roots()
    if len(roots)!=3:continue
    for omitted in roots:plans+=lib["candidates"]([a,b,c],omitted=int(omitted)%p)
plans.sort(key=lambda x:x["estimate"])
stem="split-complex-cubic-"+tag
with (here/(stem+"-plans.json")).open("x")as out:json.dump(plans,out,indent=2)
print(tag,len(plans),"plans",[(v["poly"],v["shift"],round(v["estimate"]))for v in plans[:4]],flush=True)
rows=[];d=catalog/tasks[tag]
for case in ("max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_01"):
    with (d/"in"/(case+".in")).open()as f:
        n,m=map(int,f.readline().split());left,right=[np.fromstring(f.readline(),dtype=np.int64,sep=" ")for _ in range(2)]
    ans=np.fromfile(d/"out"/(case+".out"),dtype=np.int64,sep=" ")
    for plan in plans[:8]:
        wrong=lib["check"](plan,(left,right,ans))
        rows.append(dict(case=case,poly=plan["poly"],R=plan["R"],wrong=wrong,count=2*n))
    print(case,[v["wrong"]for v in rows[-8:]],flush=True)
with (here/(stem+"-cases.json")).open("x")as out:json.dump(rows,out,indent=2)
