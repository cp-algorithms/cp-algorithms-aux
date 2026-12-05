"""Derive bounded integer digits for the embedded plane and reuse the tentative output."""
from fractions import Fraction
import json
import itertools
import mpmath as mp
from prepare import here,work,store
from quarters import once

mp.mp.dps=75
def fmt(x):
    if isinstance(x,list):return "{"+",".join(fmt(v) for v in x)+"}"
    if isinstance(x,int):return str(x)
    return float(x).hex()

for tag,p,bits,plans in (("billion",1000000007,18,"small-cubic-plans"),("regular",998244353,17,"small-cubic-998-plans")):
    plan=next(q for q in json.loads((here/(plans+".json")).read_bytes()) if q["poly"]==[1,0,1])
    roots=mp.polyroots([1,*plan["poly"]])
    r=next(x for x in roots if not mp.im(x));c=next(x for x in roots if mp.im(x)>0)
    kernel=[];bases=[]
    for d in plan["pair"]:
        e,f=d["e"],d["f"]
        def solve(z):
            for i,j in itertools.combinations(range(3),2):
                det=e[i]*f[j]-e[j]*f[i]
                if not det:continue
                x=Fraction(z[i]*f[j]-z[j]*f[i],det);y=Fraction(e[i]*z[j]-e[j]*z[i],det)
                assert x.denominator==y.denominator==1 and all(x*u+y*v==w for u,v,w in zip(e,f,z))
                return [int(x),int(y)]
        u,v=solve(d["U"]),solve(d["V"]);k,t=d["k"]
        assert k*u[0]+t*v[0]==p and k*u[1]+t*v[1]==0
        assert abs(u[0]*v[1]-u[1]*v[0])==p
        assert abs(u[0])+abs(v[0])<1<<bits and abs(u[1])+abs(v[1])<1<<(32-bits)
        kernel.append(u+v)
        def embed(z):
            def ev(t):return z[0]+t*(z[1]+t*z[2])
            return [ev(r),mp.re(ev(c)),mp.im(ev(c))]
        bases.append([embed(e),embed(f)])
    constants=f"constexpr int plane_bits={bits};\nconstexpr int plane_kernel[2][4]={fmt(kernel)};\nconstexpr double plane_basis[2][2][3]={fmt(bases)};"
    template=once((here/"cubic-plane.hpp").read_text(),"PLANE_CONSTANTS",constants)
    s=(work/(("billion-cubic-split-verified-batched" if tag=="billion" else "regular-cubic-split-verified")+".cpp")).read_text()
    start=s.index("template<int operand>\nstd::pair<vftype,vpoint> lift(u32x4 words)",s.index("namespace cubic_fft {"))
    end=s.index("\n}",start)+2
    s=s[:start]+template+s[end:]
    store(tag+"-cubic-plane-six",s)
    m=s.index("template<class Words> bool multiply(Words& a,Words const& b)",s.index("void fill_split("))
    start=s.index("    phasevector<2> l(0),m(0);",m)
    end=s.index("    weights ir(n,-log_real)",start)
    body=once(s[end:],"    Words answer(2*n);\n","")
    for count in (4,5):
        new=(here/"cubic-plane-cache.hpp").read_text().replace("FIVE_SPECTRA","true" if count==5 else "false")
        suffix="four" if count==4 else "five"
        store(tag+"-cubic-plane-"+suffix,s[:start]+new+body)
