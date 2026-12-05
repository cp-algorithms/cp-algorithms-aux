"""Find a partner lifting plane whose finite-field product scale is a scalar."""
from itertools import product
import json
import math
import runpy
import numpy as np
from fpylll import IntegerMatrix,LLL
from measure import here

def amplification(z):
    x=abs(z)
    if abs(x-1)<1e-7:return 1.
    return max(1.,1/x)*(x*x-1)/(2*math.log(x))

def plans_for(p,file):
    lib=runpy.run_path(str(here/"small-cubic.py"),init_globals={"prime":p})
    eg,reduce,normal,lin,mul=[lib[k] for k in ("eg","reduce","normal","lin","mul")]
    result=[]
    for plan in json.loads((here/file).read_bytes()):
        R,S,tr,tc=plan["R"],plan["S"],plan["tr"],complex(*plan["tc"])
        mat=np.array([[1,tr,tr*tr],[1,tc.real,(tc*tc).real],[0,tc.imag,(tc*tc).imag]])
        inv=np.asarray(plan["inverse"])
        metric=mat.T@np.diag([1.,2.,2.])@mat
        def dot(x,y):return np.dot(x,metric@np.asarray(y))
        def projected(v):return ((v[0]-S*v[2])%p,(v[1]-R*v[2])%p)
        best=None
        for left in plan["pair"]:
            u,v=left["s"]
            # The line normal to (v,-u,uR-vS) is exactly the lifts of (u,v).
            # Apply that formula to the finite conjugate (u-Rv,-v).
            u,v=(u-R*v)%p,-v%p
            axis=[v,-u,(u*R-v*S)%p]
            pivot=next(i for i,b in enumerate(axis) if b%p)
            order=[pivot]+[j for j in range(3) if j!=pivot]
            axis=[axis[k]*pow(axis[pivot],-1,p)%p for k in order]
            basis=IntegerMatrix.from_matrix([axis,[0,p,0],[0,0,p]])
            LLL.reduction(basis)
            candidates=set()
            for comb in product(range(-1,2),repeat=3):
                g=[0,0,0]
                for j,k in enumerate(order):g[k]=sum(comb[i]*int(basis[i,j]) for i in range(3))
                g=normal(g)
                if g is None or g[pivot]%p==0:continue
                if all((g[k]-g[pivot]*axis[j])%p==0 for j,k in enumerate(order)):
                    candidates.add(g)
            for g in candidates:
                i,j,k=g;d,x,y=eg(i,j)
                if not d:continue
                e,f=reduce((j//d,-i//d,0),(-k*x,-k*y,d),dot)
                se,sf=projected(e),projected(f)
                if se==(0,0):e,f,se,sf=f,e,sf,se
                if se==(0,0):continue
                idx=0 if se[0] else 1
                rho=sf[idx]*pow(se[idx],-1,p)%p
                assert tuple(z*rho%p for z in se)==sf
                scalar,zero=mul(left["s"],se,R,S)
                assert zero==0 and scalar!=0
                U,V=reduce((p,0),(-rho,1),lambda a,b:dot(lin(a,e,f),lin(b,e,f)))
                det=U[0]*V[1]-U[1]*V[0]
                assert abs(det)==p
                lattice=[lin(t,e,f) for t in (U,V)]
                assert all(projected(t)==(0,0) for t in lattice)
                values=mat@np.array(lattice).T
                variance=(values*values).sum(axis=1)/12
                real=float(np.sqrt(variance[0]));cp=float(np.sqrt(variance[1]+variance[2]))
                for shift in range(-2,3):
                    rs=left["rms"][0]*real*amplification(tr+shift)
                    cs=left["rms"][1]*cp*amplification(tc+shift)/np.sqrt(2)
                    risk=float(np.sqrt(((inv*np.array([rs,cs,cs]))**2).sum(axis=1)).max())
                    if best is None or risk<best["estimate"]:
                        best=dict(estimate=risk,normal=list(g),scale=scalar,e=e,f=f,
                                  left=left["s"],right=se,rms=[real,cp],shift=shift,
                                  U=lattice[0],V=lattice[1],k=[V[1]*(det//p),-U[1]*(det//p)])
        if best is not None:result.append(dict(poly=plan["poly"],baseline=plan["estimate"],partner=best))
    return result

if __name__=="__main__":
    all_results={}
    for p,file in [(1000000007,"small-cubic-plans.json"),(998244353,"small-cubic-998-plans.json")]:
        rows=plans_for(p,file)
        best=min(rows,key=lambda r:r["partner"]["estimate"])
        original=min(r["baseline"] for r in rows)
        print(p,len(rows),best["poly"],best["partner"]["estimate"]/original,flush=True)
        all_results[p]=dict(rows=rows,best_ratio=best["partner"]["estimate"]/original)
    with (here/"conjugate-plane-costs.json").open("x") as f:json.dump(all_results,f,indent=2)
