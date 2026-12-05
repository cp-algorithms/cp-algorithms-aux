"""Use both Gaussian-plane kernel columns to lift with low 32-bit products."""
import ast
import re
import mpmath as mp
from prepare import here,work,store
from quarters import once

mp.mp.dps=75
roots=mp.polyroots([1,1,0,1])
r=next(t for t in roots if not mp.im(t));c=next(t for t in roots if mp.im(t)>0)
def embed(v):
    f=lambda z:v[0]+z*(v[1]+z*v[2])
    return [f(r),mp.re(f(c)),mp.im(f(c))]
def cpp(x):
    if isinstance(x,(list,tuple)):return "{"+",".join(map(cpp,x))+"}"
    if isinstance(x,int):return str(x)
    return float(x).hex()

for tag,p,original,filename in (("billion",1000000007,here/"billion-packed-cubic.cpp","small-cubic-plans"),
                               ("regular",998244353,work/"regular-cubic-plane-four-batched.cpp","small-cubic-998-plans")):
    import json
    original=original.read_text().split("namespace cubic_fft {")[1]
    def const(name):
        x=next(l for l in original.splitlines() if l.startswith(name+"="))
        return ast.literal_eval(x.split("=",1)[1][:-1].replace("{","[").replace("}","]"))
    U=const("constexpr int plane_kernel[2][4]")
    quot=const("constexpr double quotients[2][2]")
    pair=next(x["pair"] for x in json.loads((here/(filename+".json")).read_bytes()) if x["poly"]==[1,0,1])
    # The native source may use the opposite basis orientation. Read e,f and reconstruct
    # the actual kernel columns in that basis from the source's two integer-plane digits.
    actual=[]
    for row,u in zip(quot,U):
        d=next(z for z in pair if z["k"]==list(row))
        e,f=d["e"],d["f"]
        def linear(l,h):return [e[j]*l+f[j]*h for j in range(3)]
        assert linear(u[0],u[1])==d["U"] and linear(u[2],u[3])==d["V"]
        actual.append(d)
    C=1<<32
    mult=[[int(t)*pow(p,-1,C)%C for t in row] for row in quot]
    values=[[[x/C for x in embed(d["e"])],[-x/C for x in embed(d["U"])],[-x/C for x in embed(d["V"])]] for d in actual]
    proj=const("constexpr uint32_t projection[2][3]")
    result=[[a*(C*C)%p for a in row] for row in proj]
    base=(work/(tag+"-dyadic-left.cpp")).read_text()
    node=base.index("namespace cubic_fft {")
    head,base=base[:node],base[node:]
    line=next(l for l in base.splitlines() if l.startswith("constexpr uint32_t projection[2][3]="))
    base=once(base,line,"constexpr uint32_t projection[2][3]="+cpp(result)+";")
    a=base.index("constexpr int dyadic_bits");b=base.index("template<size_t j> u32x8 project_three",a)
    body="""constexpr uint32_t multipliers[2][2]=MULT;
constexpr double planes[2][3][3]=BASIS;
template<int operand> auto evaluate_words(u32x4 words) {
    auto x=__builtin_convertvector(i32x4(words),vftype);
    auto y=__builtin_convertvector(i32x4(words*multipliers[operand][0]),vftype);
    auto z=__builtin_convertvector(i32x4(words*multipliers[operand][1]),vftype);
    auto value=[&](size_t j) {
        auto const& v=planes[operand];
        return x*v[0][j]+y*v[1][j]+z*v[2][j];
    };
    return std::pair{value(0),vpoint{value(1),value(2)}};
}
""".replace("MULT",cpp(mult)).replace("BASIS",cpp(values))
    base=base[:a]+body+base[b:]
    for suffix in ("plain","conditional"):
        s=base
        if suffix=="conditional":
            old=(work/(tag+"-dyadic-conditional.cpp")).read_text()
            q=old.index("        std::array<vftype,3> raw;",old.index("namespace cubic_fft {"))
            end=old.index("        return std::array{centered::residue",q)
            a=s.index("        std::array<vftype,3> raw;")
            b=s.index("        return std::array{centered::residue",a)
            s=s[:a]+old[q:end]+s[b:]
        name=tag+"-wide-plane-"+suffix
        store(name,head+s)
        store(name+"-raw",head+once(s,"    if(!product_check::certified(a,b,answer)) return false;",""))
