"""Three real embeddings make three identical half-length negacyclic complex products."""
import itertools
import json
import math
import runpy
import sys
import mpmath as mp
import numpy as np
import sympy as sp
from measure import here,catalog,tasks

tag="regular" if "regular" in sys.argv[1:] else "billion"
split="split" in sys.argv[1:]
p=998244353 if tag=="regular" else 1000000007
lib=runpy.run_path(str(here/"small-cubic.py"),init_globals={"prime":p})
mp.mp.dps=64
def best(poly,omitted=None):
    a,b,c=poly;r=lib["residue_root"](a,b,c) if omitted is None else omitted
    if r is None:return None
    R=(a+r)%p;S=(b+r*R)%p
    roots=sorted(float(t) for t in mp.polyroots([1,*poly]))
    mat=np.array([[1,t,t*t]for t in roots]);inv=np.linalg.inv(mat)
    planes=lib["plane_lifts"](R,S,mat,mat.T@mat,2)
    if not planes:return None
    rms=np.array([np.sqrt(((mat@np.array([d["U"],d["V"]]).T)**2).sum(axis=1)/12)for d in planes])
    ij=np.triu_indices(len(planes))
    prod=rms[ij[0]]*rms[ij[1]]
    result=None
    for wrap in itertools.product(range(-4,2),range(-2,3),range(-2,3)):
        v=(wrap[1]-R*wrap[2])%p
        magnitudes=-(mat@np.array(wrap))
        if not v or min(magnitudes)<.14 or max(magnitudes)>12:continue
        def amp(x):return max(1.,1/x)*(x*x-1)/(2*math.log(x)) if abs(x-1)>1.e-8 else 1.
        factors=np.array(list(map(amp,magnitudes)))
        risk=np.sqrt(((prod*factors)**2)@(inv*inv).T).max(axis=1)
        k=int(risk.argmin())
        if result is None or risk[k]<result["estimate"]:
            result=dict(poly=poly,R=R,S=S,roots=roots,wrap=wrap,magnitudes=magnitudes.tolist(),
                        estimate=risk[k],pair=[planes[ij[0][k]],planes[ij[1][k]]])
    return result

def check(plan,left,right,expected):
    n=len(left);h=n//2;R,S=plan["R"],plan["S"]
    tr=mp.polyroots([1,*plan["poly"]])
    mat=mp.matrix([[1,t,t*t]for t in sorted(tr)])
    inv=mat**-1
    matrix=lambda M:np.array([[float(M[i,j]) for j in range(3)] for i in range(3)])
    A,B=[lib["encode"](x,d,R,S)for x,d in zip((left,right),plan["pair"])]
    phase=np.exp(1j*np.pi/(2*h)*np.arange(h))
    vals=[]
    for coeff,mag in zip(matrix(mat),plan["magnitudes"]):
        w=np.exp(np.log(mag)*np.arange(n)/n)
        def pack(z):
            real=(coeff@z)*w
            return (real[:h]+1j*real[h:])*phase
        prod=np.fft.ifft(np.fft.fft(pack(A))*np.fft.fft(pack(B)))/phase
        vals.append(np.concatenate([prod.real,prod.imag])/w)
    coord=np.rint(matrix(inv)@vals).astype(np.int64)
    # First divide out the line chosen for each operand, then unmix C_low + wrap(t)*C_high.
    ordinary=dict(**plan,shift=0)
    low,high=np.split(lib["project"](ordinary,coord),2)
    i,j,k=plan["wrap"];u,v=(i-S*k)%p,(j-R*k)%p
    high=high*pow(v,-1,p)%p;low=(low-u*high)%p
    actual=np.concatenate([low,high])
    return int(np.count_nonzero(actual[:-1]!=expected))+int(actual[-1]!=0)

plans=[]
t=sp.Symbol("t")
for a,b,c in itertools.product((0,1),range(-8,0),range(-7,8)):
    disc=a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c
    if not 0<disc<1700 or not split and math.isqrt(disc)**2==disc or c==0:continue
    if a==0 and c>0 or any(x**3+a*x*x+b*x+c==0 for x in range(-9,10)):continue
    omit=[None]
    if split:
        roots=sp.Poly(t**3+a*t*t+b*t+c,t,modulus=p).ground_roots()
        if len(roots)!=3:continue
        omit=[int(x)%p for x in roots]
    for omitted in omit:
        candidate=best([a,b,c],omitted)
        if candidate:plans.append(candidate)
plans.sort(key=lambda x:x["estimate"])
stem=("split-real-cubic-" if split else "real-cubic-")+tag
with (here/(stem+"-plans.json")).open("x") as out:json.dump(plans,out,indent=2)
print(tag,len(plans),"plans",[(v["poly"],v["wrap"],round(v["estimate"]))for v in plans[:4]],flush=True)
rows=[]
d=catalog/tasks[tag]
for case in ("max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_01"):
    with (d/"in"/(case+".in")).open() as f:
        n,m=map(int,f.readline().split())
        left,right=[np.fromstring(f.readline(),dtype=np.int64,sep=" ")for _ in range(2)]
    ans=np.fromfile(d/"out"/(case+".out"),dtype=np.int64,sep=" ")
    for plan in plans[:6]:
        assert n==m==len(left)==len(right)
        wrong=check(plan,left,right,ans)
        rows.append(dict(case=case,poly=plan["poly"],R=plan["R"],wrong=wrong,count=2*n))
    print(case,[x["wrong"] for x in rows[-6:]],flush=True)
with (here/(stem+"-cases.json")).open("x")as out:json.dump(rows,out,indent=2)
