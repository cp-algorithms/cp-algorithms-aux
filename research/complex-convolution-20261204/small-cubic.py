"""Search small-discriminant cubic fields for shorter and better-conditioned coefficient lifts."""
import itertools
import json
import math
import runpy
import sys
import numpy as np
from fpylll import IntegerMatrix,LLL
from measure import here,catalog,tasks
prior=runpy.run_path(str(here/"cubic-planes.py"))
eg,reduce,normal,lin,inputs=[prior[k] for k in ("eg","reduce","normal","lin","inputs")]
tag="regular" if __name__=="__main__" and sys.argv[1:]==["regular"] else "billion"
p=globals().get("prime",998244353 if tag=="regular" else 1000000007)
def residue_root(a,b,c):
    def mul(x,y):
        z=[0]*5
        for i in range(3):
            for j in range(3):z[i+j]+=x[i]*y[j]
        for i in (4,3):
            z[i-1]-=a*z[i];z[i-2]-=b*z[i];z[i-3]-=c*z[i]
        return [v%p for v in z[:3]]
    x,y,m=[0,1,0],[1,0,0],p
    while m:
        if m&1:y=mul(y,x)
        x=mul(x,x);m>>=1
    def trim(z):
        while z and not z[-1]:z.pop()
        return z
    u,v=[c%p,b%p,a%p,1],trim([y[0],(y[1]-1)%p,y[2]])
    while v:
        while len(u)>=len(v):
            k=len(u)-len(v);q=u[-1]*pow(v[-1],-1,p)%p
            for j,x in enumerate(v):u[k+j]=(u[k+j]-q*x)%p
            trim(u)
        u,v=v,u
    return -u[0]*pow(u[1],-1,p)%p if len(u)==2 else None

def plane_lifts(R,S,mat,metric,extent):
    def dot(x,y):return sum(x[i]*sum(metric[i,j]*y[j] for j in range(3))for i in range(3))
    def project(v):return (v[0]-S*v[2])%p,(v[1]-R*v[2])%p
    rm=IntegerMatrix.from_matrix([[1,0,-S],[0,1,-R],[0,0,p]])
    LLL.reduction(rm)
    vecs=[[int(rm[j,i])for i in range(3)] for j in range(3)]
    dirs=[]
    ns={normal(tuple(sum(k*v[i]for k,v in zip(ks,vecs))for i in range(3)))for ks in itertools.product(range(-extent,extent+1),repeat=3)}-{None}
    for g in ns:
        i,j,k=g;d,x,y=eg(i,j)
        if not d:continue
        e,f=reduce((j//d,-i//d,0),(-k*x,-k*y,d),dot)
        se,sf=project(e),project(f)
        if se==(0,0):e,f,se,sf=f,e,sf,se
        # If the finite quadratic splits, the selected line must survive at both roots.
        if (se[0]*(se[0]-R*se[1])+S*se[1]*se[1])%p==0:continue
        q=0 if se[0] else 1
        rho=sf[q]*pow(se[q],-1,p)%p
        assert tuple(z*rho%p for z in se)==sf
        def planar(z,w):return dot(lin(z,e,f),lin(w,e,f))
        u,v=reduce((p,0),(-rho,1),planar)
        det=u[0]*v[1]-u[1]*v[0];assert abs(det)==p
        U,V=lin(u,e,f),lin(v,e,f)
        assert project(U)==project(V)==(0,0)
        sev=mat@np.array([U,V]).T
        var=(sev*sev).sum(axis=1)/12
        dirs.append(dict(e=e,f=f,U=U,V=V,k=[v[1]*(det//p),-u[1]*(det//p)],s=se,
                         rms=[float(np.sqrt(var[0])),float(np.sqrt(var[1]+var[2]))]))
    return dirs

def candidates(poly,all_planes=False,omitted=None):
    a,b,c=poly;r=residue_root(a,b,c) if omitted is None else omitted
    if r is None:return []
    R=(a+r)%p;S=(b+r*R)%p
    roots=np.roots([1,*poly]);tr=min(roots,key=lambda x:abs(x.imag)).real.item()
    tc=max(roots,key=lambda x:x.imag).item()
    mat=np.array([[1,tr,tr*tr],[1,tc.real,(tc*tc).real],[0,tc.imag,(tc*tc).imag]])
    inv=np.linalg.inv(mat)
    metric=mat.T@np.diag([1.,2.,2.])@mat
    dirs=plane_lifts(R,S,mat,metric,2 if all_planes else 1)
    if all_planes:
        return dict(poly=poly,R=R,S=S,tr=tr,tc=[tc.real,tc.imag],inverse=inv.tolist()),dirs
    best=None
    for shift in range(-2,3):
        def amplify(size):
            if abs(size-1)<1.e-7:return 1.
            # Largest untwist and mean square of a uniform exponent.
            return max(1.,1/size)*(size*size-1)/(2*math.log(size))
        wr,wc=amplify(abs(tr+shift)),amplify(abs(tc+shift))
        for da,db in itertools.combinations_with_replacement(dirs,2):
            ra,ca=da["rms"];rb,cb=db["rms"]
            scales=np.array([ra*rb*wr,ca*cb*wc/np.sqrt(2),ca*cb*wc/np.sqrt(2)])
            risk=float(np.sqrt(((inv*scales)**2).sum(axis=1)).max())
            if best is None or risk<best[0]:best=(risk,shift,da,db)
    if best is None:return []
    risk,sh,da,db=best
    return [dict(poly=poly,R=R,S=S,tr=tr,tc=[tc.real,tc.imag],inverse=inv.tolist(),
                 shift=sh,pair=[da,db],estimate=risk)]

def search():
    polys=[]
    for a,b,c in itertools.product([0,1],range(-5,6),range(-5,6)):
        discr=a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c
        if not -600<=discr<0 or c==0 or any(t**3+a*t*t+b*t+c==0 for t in range(-7,8)):continue
        if a==0 and c>0:continue
        polys.extend(candidates([a,b,c]))
    return sorted(polys,key=lambda plan:plan["estimate"])

def encode(x,plane,R,S):
    a,b=[(x*k+p//2)%p-p//2 for k in plane["k"]]
    z=[(a*u+b*v)//p for u,v in zip(plane["U"],plane["V"])]
    assert np.array_equal((z[0]-S*z[2])%p,x*plane["s"][0]%p)
    assert np.array_equal((z[1]-R*z[2])%p,x*plane["s"][1]%p)
    return z
def mul(x,y,R,S):
    ac=x[0]*y[0]%p;bd=x[1]*y[1]%p
    return (ac-S*bd)%p,(x[0]*y[1]+x[1]*y[0]-R*bd)%p
def embeddings(plan,A,B):
    tr,tc,shift=plan["tr"],complex(*plan["tc"]),plan["shift"]
    h=len(A[0]);j=np.arange(h)/h;values=[]
    for z in (tr,tc):
        lam=complex(z+shift)
        if lam.imag==0 and lam.real>0:
            w=np.exp(j*np.log(lam.real))
            x=(A[0]+z*(A[1]+z*A[2]))*w;y=(B[0]+z*(B[1]+z*B[2]))*w
            values.append(np.fft.irfft(np.fft.rfft(x)*np.fft.rfft(y),n=h)/w)
        else:
            w=np.exp(j*np.log(lam));x=(A[0]+z*(A[1]+z*A[2]))*w;y=(B[0]+z*(B[1]+z*B[2]))*w
            values.append(np.fft.ifft(np.fft.fft(x)*np.fft.fft(y))/w)
    rs,cs=values
    return np.asarray(plan["inverse"])@np.array([rs.real,cs.real,cs.imag])
def project(plan,coord):
    R,S=plan["R"],plan["S"]
    a,b=plan["pair"];shift=plan["shift"]
    denom=mul(a["s"],b["s"],R,S);conj=((denom[0]-R*denom[1])%p,-denom[1])
    norm=mul(denom,conj,R,S);assert norm[1]==0
    iv=pow(norm[0],-1,p);recip=tuple(iv*x%p for x in conj)
    x,y,z=[v%p for v in coord];lo,hi=mul(((x-S*z)%p,(y-R*z)%p),recip,R,S)
    return np.concatenate(((lo-shift*hi)%p,hi))
def check(plan,data):
    a,b,ans=data;R,S=plan["R"],plan["S"]
    A,B=[encode(x,d,R,S)for x,d in zip((a,b),plan["pair"])]
    obs=embeddings(plan,A,B)
    out=project(plan,np.rint(obs).astype(np.int64))
    return int(np.count_nonzero(out[:-1]!=ans))+int(out[-1]!=0)
if __name__=="__main__":
    label="small-cubic" if tag=="billion" else "small-cubic-998"
    path=here/(label+"-plans.json")
    if path.exists():plans=json.loads(path.read_bytes())
    else:
        plans=search()
        with path.open("x") as f:json.dump(plans,f,indent=2)
    rows=[]
    for i,case in enumerate(["max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_01"]):
        if tag=="billion":data=inputs(case)
        else:
            d=catalog/tasks[tag]
            with (d/"in"/(case+".in")).open() as f:
                n,m=map(int,f.readline().split())
                x,y=(np.fromstring(f.readline(),dtype=np.int64,sep=" ")for _ in range(2))
            assert n==len(x)==len(y)==m
            data=x,y,np.fromfile(d/"out"/(case+".out"),dtype=np.int64,sep=" ")
        for plan in plans[:12]:
            bad=check(plan,data);rows.append(dict(case=case,poly=plan["poly"],wrong=bad,count=2*len(data[0])))
            print(case,plan["poly"],bad,flush=True)
    with (here/(label+"-cases.json")).open("x") as f:json.dump(rows,f,indent=2)
