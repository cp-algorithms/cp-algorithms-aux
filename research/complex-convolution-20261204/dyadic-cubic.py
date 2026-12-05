"""Represent a residue by two short cubic vectors using a low-word product."""
from itertools import product, combinations_with_replacement
import json
import math
import runpy
import sys

import numpy as np
from fpylll import IntegerMatrix, LLL
from measure import here, catalog, tasks, hash_file


def vectors(rows, radius):
    basis=IntegerMatrix.from_matrix(rows)
    LLL.reduction(basis)
    rows=[[int(basis[i,j]) for j in range(3)] for i in range(3)]
    for coeff in product(range(-radius,radius+1),repeat=3):
        if next((x for x in coeff if x),0)<=0:continue
        yield tuple(sum(c*r[i] for c,r in zip(coeff,rows)) for i in range(3))


def frontier(directions):
    best=float("inf")
    for d in sorted(directions,key=lambda x:x["rms"]):
        if d["rms"][1]<best:
            best=d["rms"][1]
            yield d


def directions(p,plan):
    R,S=plan["R"],plan["S"]
    tr,tc=plan["tr"],complex(*plan["tc"])
    def projection(z):return ((z[0]-S*z[2])%p,(z[1]-R*z[2])%p)
    def embeddings(z):return (z[0]+tr*(z[1]+tr*z[2]),z[0]+tc*(z[1]+tc*z[2]))
    kernel=set()
    for K in vectors([[p,0,0],[0,p,0],[S,R,1]],2):
        g=math.gcd(*K)
        K=tuple(x//g for x in K)
        if projection(K)==(0,0):kernel.add(K)
    for K in sorted(kernel):
        kr,kc=embeddings(K)
        for bits in range(27,33):
            C=1<<bits
            pivot=next(i for i in range(3) if K[i]%2)
            order=[pivot]+[j for j in range(3) if j!=pivot]
            inv=pow(K[pivot],-1,C)
            axis=[K[j]*inv%C for j in order]
            for v in vectors([axis,[0,C,0],[0,0,C]],1):
                k=v[0]*inv%C
                U=tuple(v[order.index(j)] for j in range(3))
                assert all((u-k*t)%C==0 for u,t in zip(U,K))
                e,f=projection(U)
                if (e*(e-R*f)+S*f*f)%p==0:continue
                iv=pow(C,-1,p)
                s=[e*iv%p,f*iv%p]
                ur,uc=embeddings(U)
                yield dict(U=U,K=K,bits=bits,k=k,s=s,
                           rms=[math.hypot(ur*p/C,kr)/math.sqrt(12),
                                math.hypot(abs(uc)*p/C,abs(kc))/math.sqrt(12)])


def search(p,plan):
    ds=list(frontier(directions(p,plan)))
    tr,tc,shift=plan["tr"],complex(*plan["tc"]),plan["shift"]
    def amp(z):
        x=abs(z)
        return max(1,1/x)*(x*x-1)/(2*math.log(x)) if abs(x-1)>1e-7 else 1.
    ar,ac=amp(tr+shift),amp(tc+shift)/math.sqrt(2)
    invsq=np.asarray(plan["inverse"])**2
    def risk(pair):
        a,b=pair
        r=ar*a["rms"][0]*b["rms"][0];c=ac*a["rms"][1]*b["rms"][1]
        return float(np.sqrt(np.max(invsq@np.array([r*r,c*c,c*c]))))
    result={}
    for name,pairs in [("one",product(plan["pair"],ds)),("two",combinations_with_replacement(ds,2))]:
        pair=min(pairs,key=risk)
        result[name]=dict(pair=pair,risk=risk(pair),relative=risk(pair)/plan["estimate"])
    return dict(poly=plan["poly"],frontier=len(ds),**result)


def encode(p,x,plane,plan,lib):
    R,S=plan["R"],plan["S"]
    if "K" not in plane:return lib["encode"](x,plane,R,S)
    C=1<<plane["bits"]
    y=np.where(x>p//2,x-p,x)
    h=((y*plane["k"]+C//2)&(C-1))-C//2
    numer=[u*y-t*h for u,t in zip(plane["U"],plane["K"])]
    assert all(np.all(z%C==0) for z in numer)
    z=[t//C for t in numer]
    assert np.array_equal((z[0]-S*z[2])%p,x*plane["s"][0]%p)
    assert np.array_equal((z[1]-R*z[2])%p,x*plane["s"][1]%p)
    return z


if __name__=="__main__":
    target=here/"dyadic-cubic-plans.json"
    setup=[("billion",1000000007,"small-cubic-plans"),("regular",998244353,"small-cubic-998-plans")]
    selected=[[1,0,1],[1,-1,1],[1,1,-1],[0,1,-1]]
    if sys.argv[1:]==["search"]:
        out={}
        for tag,p,filename in setup:
            plans=json.loads((here/(filename+".json")).read_bytes())
            out[tag]=[]
            for plan in plans:
                if plan["poly"] not in selected:continue
                best=search(p,plan);out[tag].append(best)
                print(tag,best["poly"],best["frontier"],*(round(best[k]["relative"],3) for k in ("one","two")),flush=True)
        with target.open("x") as f:json.dump(out,f,indent=2)
    else:
        assert sys.argv[1:]==["check"]
        out=[];best=json.loads(target.read_bytes())
        for tag,p,filename in setup:
            plans=json.loads((here/(filename+".json")).read_bytes())
            lib=runpy.run_path(str(here/"small-cubic.py"),init_globals={"prime":p})
            data=catalog/tasks[tag];manifest=json.loads((data/"hash.json").read_bytes())
            for case in ("max_random_00","max_random_01","max_ans_zero_00"):
                inp,ref=data/"in"/(case+".in"),data/"out"/(case+".out")
                assert hash_file(inp)==manifest[inp.name] and hash_file(ref)==manifest[ref.name]
                with inp.open() as f:
                    n,m=map(int,f.readline().split())
                    x,y=(np.fromstring(f.readline(),dtype=np.int64,sep=" ") for _ in range(2))
                exact=np.fromfile(ref,dtype=np.int64,sep=" ")
                assert len(x)==len(y)==n==m and len(exact)==2*n-1
                for mode in ("one","two"):
                    for row in sorted(best[tag],key=lambda r:r[mode]["risk"])[:2]:
                        plan=next(q for q in plans if q["poly"]==row["poly"])
                        trial=dict(plan,pair=row[mode]["pair"])
                        a,b=(encode(p,t,d,trial,lib) for t,d in zip((x,y),trial["pair"]))
                        coords=np.rint(lib["embeddings"](trial,a,b)).astype(np.int64)
                        got=lib["project"](trial,coords)
                        wrong=int(np.count_nonzero(got[:-1]!=exact))+int(got[-1]!=0)
                        out.append(dict(tag=tag,mode=mode,poly=trial["poly"],case=case,wrong=wrong,count=len(got)))
                        print(tag,case,mode,trial["poly"],wrong,flush=True)
        with (here/"dyadic-cubic-products.json").open("x") as f:json.dump(out,f,indent=2)
