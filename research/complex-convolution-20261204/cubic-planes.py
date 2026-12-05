"""Choose input directions in a cubic ring, then compare their rounded products with the field oracle."""
import itertools
import json
import math
from pathlib import Path
from time import monotonic
import numpy as np
from fpylll import IntegerMatrix,LLL
from measure import here,catalog,tasks

p=1000000007
def eg(a,b):
    if not b:return (abs(a),1 if a>=0 else -1,0)
    d,x,y=eg(b,a%b)
    return d,y,x-(a//b)*y
def plus(a,b,n):return tuple(x+n*y for x,y in zip(a,b))
def lin(x,e,f):return tuple(x[0]*a+x[1]*b for a,b in zip(e,f))
def reduce(a,b,dot):
    while True:
        if dot(b,b)<dot(a,a):a,b=b,a
        k=round(dot(a,b)/dot(a,a))
        if not k:return a,b
        z=plus(b,a,-k)
        if dot(z,z)>=dot(b,b):return a,b
        b=z
def normal(g):
    v=math.gcd(*g)
    if not v:return None
    if next(x for x in g if x)<0:v=-v
    return tuple(x//v for x in g)
def project(v,r):return ((v[0]-r*r*v[2])%p,(v[1]-r*v[2])%p)

def directions(D):
    real=D**(1/3); weights=(1,real**2,real**4)
    r=pow(D,pow(3,-1,p-1),p)
    assert pow(r,3,p)==D%p
    basis=IntegerMatrix.from_matrix([[1,0,(-r*r)%p],[0,1,-r%p],[0,0,p]])
    LLL.reduction(basis)
    normals=set()
    for ks in itertools.product(range(-2,3),repeat=3):
        n=normal(tuple(sum(k*int(basis[j,i]) for j,k in enumerate(ks)) for i in range(3)))
        if n is not None:normals.add(n)
    def dot(a,b):return sum(w*x*y for w,x,y in zip(weights,a,b))
    def exposures(v):
        z=[x*real**j for j,x in enumerate(v)]
        return sum(z)**2,sum(t*t for t in z)-z[0]*z[1]-z[1]*z[2]-z[2]*z[0]
    out=[]
    for g in normals:
        a,b,c=g
        d,x,y=eg(a,b)
        if not d:continue
        e,f=reduce((b//d,-a//d,0),(-c*x,-c*y,d),dot)
        se,sf=project(e,r),project(f,r)
        j=0 if se[0] else 1
        rho=sf[j]*pow(se[j],-1,p)%p
        assert tuple(rho*x%p for x in se)==sf
        def metric(a,b):return dot(lin(a,e,f),lin(b,e,f))
        u,v=reduce((p,0),(-rho,1),metric)
        det=u[0]*v[1]-u[1]*v[0]
        assert abs(det)==p
        U,V=lin(u,e,f),lin(v,e,f)
        assert project(U,r)==project(V,r)==(0,0)
        a,b=exposures(U);c,d=exposures(V)
        out.append(dict(D=D,r=r,g=g,e=e,f=f,U=U,V=V,k=[v[1]*(det//p),-u[1]*(det//p)],s=se,
                        rms=[math.sqrt((a+c)/12),math.sqrt((b+d)/12)]))
    return out
def plans():
    chosen=[]
    for D in [2,3,4,5,6,7,9,10,11,12,13,15,17,19,21,23,25,26,28,29,30,31]:
        d=directions(D)
        def score(pair):
            (a,b),(c,e)=[v["rms"] for v in pair]
            return (a*c+2*b*e)*(D**(1/3))/3
        best=min(itertools.combinations_with_replacement(d,2),key=score)
        chosen.append(dict(D=D,score=score(best),pair=best))
    return sorted(chosen,key=lambda row:row["score"])

def encode(x,plane):
    U,V=(np.array(plane[k],dtype=np.int64) for k in ["U","V"])
    a,b=[((x*k+p//2)%p)-p//2 for k in plane["k"]]
    out=[(a*u+b*v)//p for u,v in zip(U,V)]
    assert max(np.max(np.abs(y)) for y in out)<2**25
    r=plane["r"]; x0,x1=(out[0]-(r*r%p)*out[2])%p,(out[1]-r*out[2])%p
    assert np.array_equal(x0,x*plane["s"][0]%p) and np.array_equal(x1,x*plane["s"][1]%p)
    return out
def fieldmul(a,b,r):
    v=a[1]*b[1]%p
    return ((a[0]*b[0]-(r*r%p)*v)%p,(a[0]*b[1]+a[1]*b[0]-r*v)%p)
def fieldinv(a,r):
    conjugate=((a[0]-r*a[1])%p,-a[1])
    norm=fieldmul(a,conjugate,r)
    assert norm[1]==0
    inv=pow(norm[0],-1,p)
    return tuple(x*inv%p for x in conjugate)
def inputs(case):
    data=catalog/tasks["billion"]
    with (data/"in"/(case+".in")).open() as f:
        n,m=map(int,f.readline().split())
        a,b=(np.fromstring(f.readline(),dtype=np.int64,sep=" ") for _ in range(2))
    assert n==len(a)==m==len(b)
    return a,b,np.fromfile(data/"out"/(case+".out"),dtype=np.int64,sep=" ")
def check(case,plan,data):
    a,b,ans=data;pa,pb=plan["pair"];D=plan["D"];r=pa["r"];n=len(a)
    A,B=encode(a,pa),encode(b,pb)
    u=D**(1/3);omega=np.exp(2j*np.pi/3);j=np.arange(n,dtype=np.float64)/n
    values=[]
    for z in [u,u*omega]:
        twist=np.exp(j*np.log(complex(z)))
        x=(A[0]+z*(A[1]+z*A[2]))*twist
        y=(B[0]+z*(B[1]+z*B[2]))*twist
        values.append(np.fft.ifft(np.fft.fft(x)*np.fft.fft(y))/twist)
    rr=values[0].real;z=values[1]
    coords=[np.rint(x).astype(np.int64) for x in [(rr+2*z.real)/3,(rr-z.real+np.sqrt(3.)*z.imag)/(3*u),
                                                    (rr-z.real-np.sqrt(3.)*z.imag)/(3*u*u)]]
    x,y,t=(v%p for v in coords)
    proj=((x-(r*r%p)*t)%p,(y-r*t)%p)
    inv=fieldinv(fieldmul(pa["s"],pb["s"],r),r)
    actual=np.concatenate(fieldmul(proj,inv,r))
    return dict(case=case,D=D,wrong=int(np.count_nonzero(actual[:-1]!=ans))+int(actual[-1]!=0),count=len(actual))
if __name__=="__main__":
    proposals=plans()
    record=here/"cubic-directions.json"
    encoded=json.dumps(proposals,indent=2)
    prefix=record.read_text() if record.exists() else ""
    assert encoded.startswith(prefix)
    with record.open("a") as f:f.write(encoded[len(prefix):])
    rows=[]
    for case in ["max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_01"]:
        data=inputs(case)
        for plan in proposals[:5]:
            res=check(case,plan,data);rows.append(res)
            print(case,plan["D"],res["wrong"],flush=True)
    with (here/"cubic-planes.json").open("x") as f:json.dump(rows,f,indent=2)
