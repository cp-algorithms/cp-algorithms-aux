"""Instantiate the totally real cubic field of discriminant 49 at the two split primes."""
import json
import sys
import mpmath as mp
from prepare import work,here,store
from quarters import once
mp.mp.dps=70
weights=(here/"cubic-fft.hpp").read_text()
weights=weights[weights.index("struct weights {"):weights.index("template<int operand>")]
helper=(work/"billion-cubic-split-verified-batched.cpp").read_text()
f=helper.index("template<size_t j> u32x8 project_three(")
project=helper[f:helper.index("\n}",f)+2]
def fmt(x):
    if isinstance(x,(list,tuple)):return "{"+",".join(map(fmt,x))+"}"
    return str(x) if isinstance(x,int) else float(x).hex()
for tag,p,index in [("billion",1000000007,1),("regular",998244353,2)]:
    forms=sys.argv[1:]==["forms"]
    if forms:
        plans=json.loads((here/("real-cubic-forms-"+tag+"-plans.json")).read_text())
        trials=json.loads((here/("real-cubic-forms-"+tag+"-cases.json")).read_text())
        def errors(q):return sum(t["wrong"]for t in trials if t["poly"]==q["poly"]and t["R"]==q["R"])
        plan=min(plans[:7],key=errors)
    else:
        plan=json.loads((here/("split-real-cubic-"+tag+"-plans.json")).read_text())[index]
        assert plan["poly"]==[1,-2,-1]
    roots=sorted(mp.polyroots([1,*plan["poly"]]))
    mat=mp.matrix([[1,t,t*t]for t in roots]);inv=mat**-1
    if forms:inv=mp.matrix(plan["forms"])*inv
    mag=[-sum(v*yy for v,yy in zip(plan["wrap"],[1,t,t*t]))for t in roots]
    assert min(mag)>0
    def ev(v,t):return (v[0]+v[1]*t+v[2]*t*t)/p
    a,b=plan["pair"];R,S=plan["R"],plan["S"]
    def mul(x,y):
        z=x[1]*y[1]%p
        return ((x[0]*y[0]-S*z)%p,(x[0]*y[1]+x[1]*y[0]-R*z)%p)
    den=mul(a["s"],b["s"])
    conj=((den[0]-R*den[1])%p,-den[1])
    norm=mul(den,conj);assert norm[0] and not norm[1]
    recip=[z*pow(norm[0],-1,p)%p for z in conj]
    wa,wb,wc=plan["wrap"];u,v=(wa-S*wc)%p,(wb-R*wc)%p
    col=[]
    for el in [(1,0),(0,1),(-S,-R)]:
        lo,hi=mul(el,recip);hi=hi*pow(v,-1,p)%p
        col.append(((lo-u*hi)%p,hi))
    if forms:
        back=plan["back"]
        col=[tuple(sum(col[j][side]*back[j][i]for j in range(3))%p for side in range(2))for i in range(3)]
    constants=f"""constexpr double quotients[2][2]={fmt([d["k"]for d in (a,b)])};
constexpr double embed[2][2][3]={fmt([[[ev(d[k],t)for t in roots]for k in ("U","V")]for d in (a,b)])};
constexpr double logs[3]={fmt(list(map(mp.log,mag)))},upper_scale[3]={fmt(list(map(mp.sqrt,mag)))};
constexpr double interp[3][3]={fmt([[inv[i,k]for k in range(3)]for i in range(3)])};
constexpr double upper_interp[3][3]={fmt([[inv[i,k]/mp.sqrt(mag[k])for k in range(3)]for i in range(3)])};
constexpr uint32_t projection[2][3]={fmt([[z[j]for z in col]for j in range(2)])};"""
    kernel=(here/"real-cubic-fft.hpp").read_text().replace("FIELD_PRIME",str(p)).replace("CUBIC_CONSTANTS",constants)
    kernel=kernel.replace("WEIGHT_TABLE",weights).replace("PROJECT_THREE",project)
    source=(work/("billion-bounded-batched.cpp" if tag=="billion" else "regular-bounded-packed-batched.cpp")).read_text()
    marker="bool dense_words(io::Reader& in, io::Writer& out, size_t n, size_t m)"
    source=once(source,marker,kernel+"\n"+marker)
    source=once(source,"if (!centered::multiply(a,b))","if (!centered::multiply(a,b) && !real_cubic::multiply(a,b))")
    for mode,check in [("control",""),("verified","if(!product_check::certified(a,b,answer))return false;")]:
        code=once(source,"VERIFY_PRODUCT",check)
        name=tag+("-real-forms-" if forms else "-real-cubic-")+mode
        store(name,code)
        if forms:
            head,phase=code.split("template<int Phase> struct phasevector")
            branch="if(length>=shear_min<fixed>)run.template operator()<true>();else run.template operator()<false>();"
            store(name+"-plain",head+"template<int Phase> struct phasevector"+once(phase,branch,"run.template operator()<false>();"))
