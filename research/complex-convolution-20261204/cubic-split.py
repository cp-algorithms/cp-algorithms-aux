import json
import sys
import mpmath as mp
from prepare import here,work,store
from quarters import once

mp.mp.dps=75
tag="regular" if sys.argv[1:]==["regular"] else "billion"
for label,poly in ([("cubic",[1,0,1])] if tag=="regular" else [("cubic",[1,0,1]),("parity",[1,-1,1])]):
    base=(work/(tag+"-"+label+"-control-fold.cpp")).read_text()
    tc=next(x for x in mp.polyroots([1,*poly]) if mp.im(x)>0);s=mp.sqrt(tc)
    def f(x):return float(x).hex()
    old="(Phase==7 ? "+f(2*mp.arg(tc))+" : std::numbers::pi*(double(Phase)/2))"
    base=once(base,old,f"(Phase==8 ? {f(mp.arg(tc))} : Phase==9 ? {f(mp.arg(tc)-2*mp.pi)} : {old})")
    marker="template<class Words> bool multiply(Words& a,Words const& b) {\n    size_t n=a.size(),half=n/2;"
    start=base.index(marker);end=base.index("\n}\n}",start)+len("\n}")
    constants=f"constexpr double sr={f(s.real)},si={f(s.imag)},isr={f((1/s).real)},isi={f((1/s).imag)};\n"
    routine=(here/"cubic-split.hpp").read_text()
    get="return recover(raw);" if label=="parity" else "return std::array{centered::residue(raw[0]),centered::residue(raw[1]),centered::residue(raw[2])};"
    routine=once(routine,"RETURN_DIGITS",get)
    for mode in ["control","checked"]:
        code=base[:start]+constants+routine.replace("CUBIC_CHECK","" if mode=="control" else "if(!product_check::certified(a,b,answer))return false;")+base[end:]
        store(tag+"-"+label+"-split-"+mode,code)
