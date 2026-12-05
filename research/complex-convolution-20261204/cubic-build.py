import json
import math
import sys
import mpmath as mp
from prepare import here,work,store
from quarters import once

regular=sys.argv[1:]==["regular"]
p=998244353 if regular else 1000000007
tag="regular" if regular else "billion"
parity_mode=sys.argv[1:]==["parity"]
if parity_mode:
    plan=json.loads((here/"cubic-local-plans.json").read_bytes())[2]
    assert plan["poly"]==[1,-1,1] and plan["rules"]==[[2,1]]
else:
    plans="small-cubic-998-plans.json" if regular else "small-cubic-plans.json"
    plan=next(q for q in json.loads((here/plans).read_bytes()) if q["poly"]==[1,0,1])
assert plan["shift"]==0
mp.mp.dps=75
roots=mp.polyroots([1,*plan["poly"]]);tr=next(x for x in roots if not mp.im(x));tc=next(x for x in roots if mp.im(x)>0)
assert tr<0
def evalv(z,t):return z[0]+t*(z[1]+t*z[2])
def basis(z):
    real,complex=evalv(z,tr)/p,evalv(z,tc)/p
    return [real,complex.real,complex.imag]
def fmt(x):
    if isinstance(x,list):return "{"+",".join(fmt(y) for y in x)+"}"
    if isinstance(x,int):return str(x)
    return float(x).hex()
mat=mp.matrix([[1,tr,tr*tr],[1,tc.real,(tc*tc).real],[0,tc.imag,(tc*tc).imag]])
inv=mat**-1
def fm(a,b):
    R,S=plan["R"],plan["S"]
    v=a[1]*b[1]%p
    return ((a[0]*b[0]-S*v)%p,(a[0]*b[1]+a[1]*b[0]-R*v)%p)
a,b=plan["pair"]
den=fm(a["s"],b["s"]);conj=((den[0]-plan["R"]*den[1])%p,-den[1])
norm=fm(den,conj);assert norm[1]==0
iv=tuple(x*pow(norm[0],-1,p)%p for x in conj)
cols=[fm(z,iv)for z in [(1,0),(0,1),(-plan["S"]%p,-plan["R"]%p)]]
constants=f"""constexpr double quotients[2][2]={fmt([d['k'] for d in (a,b)])};
constexpr double embed[2][2][3]={fmt([[basis(d[k]) for k in ('U','V')] for d in (a,b)])};
constexpr double interp[3][3]={fmt([[inv[i,j]for j in range(3)]for i in range(3)])};
constexpr uint32_t projection[2][3]={fmt([[z[k]for z in cols]for k in range(2)])};
constexpr double log_real={fmt(mp.log(abs(tr)))},log_complex={fmt(mp.log(abs(tc)))};"""
src=(here/("regular-bounded-packed.cpp" if regular else "billion-bounded.cpp")).read_text()
a=src.index("template<int Phase> struct phasevector")
old="std::numbers::pi * (double(Phase) / 2) / (1ull << (i - 2))"
src=src[:a]+once(src[a:],old,f"(Phase==7 ? {fmt(2*mp.arg(tc))} : std::numbers::pi*(double(Phase)/2))/(1ull<<(i-2))")
mark="bool dense_words(io::Reader& in, io::Writer& out, size_t n, size_t m)"
kernel=(here/"cubic-fft.hpp").read_text().replace("1000000007",str(p)).replace("CUBIC_CONSTANTS",constants)
if parity_mode:
    R,C=map(mp.mpf,plan["noise"])
    # Squared error in the three embeddings gives a metric on ring coordinates.
    metric=mat.T*mp.diag([1,(R/C)**2*2,(R/C)**2*2])*mat
    scale=metric[0,0]
    coeff=[[metric[j,k]/scale for k in range(3)]for j in range(3)]
    method="template<class Words> bool multiply("
    kernel=once(kernel,method,"constexpr double metric[3][3]="+fmt(coeff)+";\n"+(here/"cubic-parity.hpp").read_text()+"\n"+method)
    before="            std::array<u32x4,3> v;"
    end="            return v;"
    i=kernel.index(before);j=kernel.index(end,i)
    kernel=kernel[:i]+"""            std::array<vftype,3> raw;
            for(size_t j=0;j<3;++j) raw[j]=r*interp[j][0]+real(c)*interp[j][1]+imag(c)*interp[j][2];
            return recover(raw);
"""+kernel[j+len(end):]
src=once(src,mark,kernel+"\n"+mark)
src=once(src,"if (!centered::multiply(a,b))","if (!centered::multiply(a,b) && !cubic_fft::multiply(a,b))")
check="if (!product_check::certified(a,b,answer)) return false;"
stem=tag+("-parity" if parity_mode else "-cubic")
store(stem+"-checked",once(src,"CUBIC_CHECK",check))
store(stem+"-probe",once(src,"CUBIC_CHECK",r'''
    if (!product_check::certified(a,b,answer)) std::fputs("cubic rejected\n",stderr);
    else std::fputs("cubic accepted\n",stderr);
'''))
store(stem+"-control",once(src,"CUBIC_CHECK","// Untimed-correctness and arithmetic-cost control."))
