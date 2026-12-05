"""Use the power-of-two cubic lifts with the existing checked three-product FFT."""
from fractions import Fraction
from itertools import combinations
import json
import math
import runpy

import mpmath as mp
from prepare import here, work, store
from quarters import once

mp.mp.dps=75
plans=json.loads((here/"dyadic-cubic-plans.json").read_bytes())
helpers=runpy.run_path(str(here/"cubic-planes.py"))
eg,reduce,normal=(helpers[k] for k in ("eg","reduce","normal"))

def cpp(v):
    if isinstance(v,(list,tuple)):return "{"+",".join(map(cpp,v))+"}"
    if isinstance(v,int):return str(v)
    return float(v).hex()

def axes(U,K,metric):
    g=normal(tuple(U[(i+1)%3]*K[(i+2)%3]-U[(i+2)%3]*K[(i+1)%3] for i in range(3)))
    a,b,c=g
    d,x,y=eg(a,b)
    E,F=reduce((b//d,-a//d,0),(-c*x,-c*y,d),metric)
    i,j=next((i,j) for i,j in combinations(range(3),2) if E[i]*F[j]!=E[j]*F[i])
    det=E[i]*F[j]-E[j]*F[i]
    def coords(z):
        lo,hi=Fraction(z[i]*F[j]-z[j]*F[i],det),Fraction(E[i]*z[j]-E[j]*z[i],det)
        assert lo.denominator==hi.denominator==1 and all(lo*a+hi*b==c for a,b,c in zip(E,F,z))
        return int(lo),int(hi)
    return E,F,coords(U),coords(K)


for tag,p,file,src in (("billion",1000000007,"small-cubic-plans",here/"billion-packed-cubic.cpp"),
                       ("regular",998244353,"small-cubic-998-plans",work/"regular-cubic-plane-four-batched.cpp")):
    poly=[1,0,1]
    plan=next(q for q in json.loads((here/(file+".json")).read_bytes()) if q["poly"]==poly)
    assert plan["shift"]==0
    ds=next(q["two"]["pair"] for q in plans[tag] if q["poly"]==poly)
    roots=mp.polyroots([1,*poly])
    r=next(t for t in roots if not mp.im(t));z=next(t for t in roots if mp.im(t)>0)
    def embed(v):
        f=lambda t:v[0]+t*(v[1]+t*v[2])
        return [f(r),mp.re(f(z)),mp.im(f(z))]
    def metric(x,y):
        a=embed(x);b=embed(y)
        return float(a[0]*b[0]+2*(a[1]*b[1]+a[2]*b[2]))
    R,S=plan["R"],plan["S"]
    def mul(x,y):
        bd=x[1]*y[1]%p
        return ((x[0]*y[0]-S*bd)%p,(x[0]*y[1]+x[1]*y[0]-R*bd)%p)
    prod=mul(ds[0]["s"],ds[1]["s"])
    conj=((prod[0]-R*prod[1])%p,-prod[1]%p)
    norm,zero=mul(prod,conj);assert zero==0 and norm!=0
    inverse=[t*pow(norm,-1,p)%p for t in conj]
    cols=[mul(v,inverse) for v in ((1,0),(0,1),(-S,-R))]
    scales=[];integer=[];basis=[];multipliers=[]
    for d in ds:
        C=1<<d["bits"]
        k=(d["k"]+C//2)%C-C//2
        U,K=d["U"],d["K"]
        scales.append([[t/C for t in embed(U)],[-t/C for t in embed(K)]])
        E,F,u,v=axes(U,K,metric)
        assert all((a-k*b)%C==0 for a,b in zip(u,v))
        assert all(abs(a)*p+abs(b)*C<C*(1<<31) for a,b in zip(u,v))
        integer.append([(u[j]-k*v[j])//C for j in (0,1)]+list(v))
        basis.append([embed(E),embed(F)])
        multipliers.append(k)
    code=src.read_text()
    node=code.index("namespace cubic_fft {")
    prefix,part=code[:node],code[node:]
    proj=next(line for line in part.splitlines() if line.startswith("constexpr uint32_t projection[2][3]="))
    part=once(part,proj,"constexpr uint32_t projection[2][3]="+cpp(list(zip(*cols)))+";")
    a=part.index("// The selected lift lives")
    b=part.index("template<size_t j> u32x8 project_three(",a)
    core="""constexpr int dyadic_bits[2]=BITS, multiplier[2]=MULTIPLIER;
CONSTANTS
template<int operand> auto evaluate_words(u32x4 words) {
    constexpr int bits=dyadic_bits[operand],k=multiplier[operand];
    auto centered=i32x4(words-(u32x4(words>p/2)&p));
    COORDINATES
    auto x=__builtin_convertvector(first,vftype),y=__builtin_convertvector(second,vftype);
    auto value=[&](size_t j) {return x*basis[operand][0][j]+y*basis[operand][1][j];};
    return std::pair{value(0),vpoint{value(1),value(2)}};
}
""".replace("BITS",cpp([d["bits"] for d in ds])).replace("MULTIPLIER",cpp(multipliers))
    tail=part[b:]
    if "void fill_split(" in tail:
        a0=tail.rindex("template<int operand>",0,tail.index("void fill_split("))
        b0=tail.index("template<class Words> bool multiply(",a0)
        tail=tail[:a0]+tail[b0:]
    a0=tail.index("    // The tentative output")
    b0=tail.index("    auto product=",a0)
    tail=tail[:a0]+"""    phasevector<2> l(0),m(0);
    l.r.resize(h/flen);m.r.resize(h/flen);
    weights rw(n,log_real),cw(n,log_complex);
    auto read=[&]<int operand>(size_t j) {
        auto const& input=operand==0?a:b;
        u32x4 words;
        std::memcpy(&words,input.data()+j,sizeof(words));
        return evaluate_words<operand>(words);
    };
    auto real_fill=[&]<int operand>(auto& out) {
        auto one=[&](size_t j){return read.template operator()<operand>(j).first*rw.at(j);};
        for(size_t i=0;i<h;i+=flen)out.at(i)={one(i),one(h+i)};
    };
    real_fill.template operator()<0>(l);real_fill.template operator()<1>(m);
"""+tail[b0:]
    a0=tail.index("        auto read=[&](size_t j)")
    b0=tail.index("        const vpoint s",a0)
    tail=tail[:a0]+tail[b0:]
    tail=once(tail,"auto u=read(i),v=read(h+i)*s;",
              "auto u=read.template operator()<operand>(i).second,v=read.template operator()<operand>(h+i).second*s;")
    tail=once(tail,"    weights ir(n,-log_real),ic(n,-log_complex);",
              "    spectrum_vector{}.swap(w.r);\n    Words answer(2*n);\n    weights ir(n,-log_real),ic(n,-log_complex);")
    for exact in (False,True):
        if exact:
            constants="constexpr int kernel[2][4]="+cpp(integer)+";\nconstexpr double basis[2][2][3]="+cpp(basis)+";"
            body="""// q rounds centered*k/2^bits, ties towards positive infinity.
    auto wide=_mm256_cvtepi32_epi64(__m128i(centered));
    auto prod=u64x4(_mm256_mul_epi32(wide,_mm256_set1_epi32(k)));
    auto high=(prod+(uint64_t(1)<<(bits-1)))>>bits;
    auto q=__builtin_convertvector(high,u32x4);
    auto const& h=kernel[operand];
    auto first=i32x4(u32x4(centered)*uint32_t(h[0])+q*uint32_t(h[2]));
    auto second=i32x4(u32x4(centered)*uint32_t(h[1])+q*uint32_t(h[3]));"""
        else:
            constants="constexpr double basis[2][2][3]="+cpp(scales)+";"
            body="""auto first=centered;
    auto low=u32x4(centered)*uint32_t(k);
    auto second=i32x4(low<<(32-bits))>>(32-bits);"""
        result=prefix+part[:a]+core.replace("CONSTANTS",constants).replace("COORDINATES",body)+tail
        name=tag+"-dyadic-"+("integer" if exact else "direct")
        store(name,result)
        store(name+"-raw",once(result,"    if(!product_check::certified(a,b,answer)) return false;",""))
