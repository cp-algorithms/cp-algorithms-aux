"""Check a 1-real + 1-complex cubic-ring convolution against GMP before optimizing it."""
from functools import lru_cache
import json
from pathlib import Path
import gmpy2
import numpy as np
from measure import here,catalog,tasks

p=1000000007
B=1000
h=1<<19
assert B**3+7==p and p%3==2
u=-np.cbrt(7.)
omega=np.exp(2j*np.pi/3)
roots=[u,u*omega]
j=np.arange(h,dtype=np.float64)/h
twists=[np.exp(j*complex(np.log(abs(z)),np.angle(complex(z)))) for z in roots]

@lru_cache(maxsize=4)
def ones(n):return gmpy2.mpz.from_bytes(np.ones(n,dtype="<u8").tobytes(),"little")
def pack(a):
    b=int(a.min())
    return gmpy2.mpz.from_bytes((a-b).astype("<u8").tobytes(),"little")+b*ones(len(a))
def unpack(z):
    raw=np.frombuffer((z+(ones(2*h)<<63)).to_bytes(16*h,"little"),dtype="<u8")
    return (raw^np.uint64(1<<63)).view("<i8")
def signed(x):return (x+p//2)%p-p//2
def digits(x):
    x=signed(x);hi=(x+B*B//2)//(B*B);lo=x-hi*(B*B)
    return lo,hi

def check(name,a,b,expected):
    l,k=digits(a);m,t=digits(b)
    ll,kk,mm,tt=map(pack,(l,k,m,t))
    z0=ll*mm;z2=kk*tt;z1=(ll+kk)*(mm+tt)-z0-z2
    # For each ordinary coefficient, (l-K*t^2-B*K*t)(m-T*t^2-B*T*t)
    # gives U-14B*W, -B*V-7W, -V+B^2*W, where t^3=-7.
    v=[unpack(z0-14*B*z2),unpack(-B*z1-7*z2),unpack(-z1+B*B*z2)]
    exact=[v[0][:h]-7*v[2][h:],v[1][:h]+v[0][h:],v[2][:h]+v[1][h:]]
    def field(z):
        x,y,t=[a%p for a in z]
        return np.concatenate(((x-B*B*t)%p,(y-B*t)%p))
    assert np.array_equal(field(exact)[:-1],expected) and field(exact)[-1]==0
    embeddings=[]
    for root,twist in zip(roots,twists):
        gen=-root*(B+root)
        f=(l+gen*k)*twist
        g=(m+gen*t)*twist
        embeddings.append(np.fft.ifft(np.fft.fft(f)*np.fft.fft(g))/twist)
    real=embeddings[0].real
    z=embeddings[1]
    got=[(real+2*z.real)/3,(real-z.real+np.sqrt(3.)*z.imag)/(3*u),
         (real-z.real-np.sqrt(3.)*z.imag)/(3*u*u)]
    rounded=[np.rint(x).astype(np.int64) for x in got]
    diff=[np.abs(x-y) for x,y in zip(got,exact)]
    return dict(input=name,coefficients=len(expected),wrong_field=int(np.count_nonzero(field(rounded)[:-1]!=expected)),
                wrong_integers=[int(np.count_nonzero(x!=y)) for x,y in zip(rounded,exact)],
                maximum_error=[float(x.max()) for x in diff],max_coordinate=[int(np.max(np.abs(x))) for x in exact])

data=catalog/tasks["billion"]
rows=[]
for case in ["max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_01"]:
    with (data/"in"/(case+".in")).open() as f:
        assert list(map(int,f.readline().split()))==[h,h]
        a=np.fromstring(f.readline(),dtype=np.int64,sep=" ");b=np.fromstring(f.readline(),dtype=np.int64,sep=" ")
    expected=np.fromfile(data/"out"/(case+".out"),dtype=np.int64,sep=" ")
    rows.append(check(case,a,b,expected));print(rows[-1],flush=True)
with (here/"cubic-embedding.json").open("x") as f:json.dump(dict(n=h,polynomial="t^3+7",cases=rows),f,indent=2)
