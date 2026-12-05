"""Use the same cubic directions on doubled residues and undo the factor in projection."""
import re
from prepare import work, store
from quarters import once

for tag,p in (("billion",1000000007),("regular",998244353)):
    for count in (1,2):
        s=(work/(tag+"-dyadic-conditional.cpp")).read_text()
        start=s.index("namespace cubic_fft {")
        head,s=s[:start],s[start:]
        mark="    auto centered=i32x4(words-(u32x4(words>p/2)&p));"
        double="    if constexpr(operand==0)" if count==1 else "    "
        s=once(s,mark,double+"words=words+words-(u32x4(words>p/2)&p);\n"+mark)
        line=next(t for t in s.splitlines() if t.startswith("constexpr uint32_t projection[2][3]"))
        lhs,values=line.split("=")
        inv=pow(1<<count,-1,p)
        s=once(s,line,lhs+"="+re.sub(r"\d+",lambda m:str(int(m[0])*inv%p),values))
        name=tag+"-dyadic-double-"+("left" if count==1 else "both")
        store(name,head+s)
        store(name+"-raw",head+once(s,"    if(!product_check::certified(a,b,answer)) return false;",""))
