"""Recover isolated bad coefficients from the checks the cubic FFT already computes."""
from prepare import here, work, store
from quarters import once

for tag in ("billion","regular"):
    s=(work/(tag+"-dyadic-left.cpp")).read_text()
    start=s.index("namespace product_check {")
    end=s.index("namespace centered {",start)
    head,part,tail=s[:start],s[start:end],s[end:]
    part=once(part,"constexpr size_t block=64;","constexpr size_t block=96;")
    part=once(part,"// Distinct x^64-s are coprime. At most floor(deg(error)/64) values of s can",
              "// Distinct X^block-s are coprime. At most floor(deg(error)/block) values of s can")
    store(tag+"-dyadic-check96",head+part+tail)
    part=once(part,"bool agrees(remainder const& x,remainder const& y,remainder const& z,uint32_t s) {",
              "bool agrees(remainder const& x,remainder const& y,remainder const& z,uint32_t s,remainder* error=nullptr) {")
    part=once(part,"        if((uint64_t(product[j]%prime)+s*tail)%prime!=z[j]) return false;",
              """        uint32_t value=(uint64_t(product[j]%prime)+s*tail)%prime;
        if(error) (*error)[j]=(value+prime-z[j])%prime;
        else if(value!=z[j])return false;""")
    marker="// Distinct X^block-s are coprime."
    part=once(part,marker,(here/"remainder-repair.hpp").read_text()+"\n"+marker)
    part=once(part,"bool certified(auto const& a,auto const& b,auto const& c) {",
              "template<bool may_repair=false> bool certified(auto const& a,auto const& b,auto& c) {")
    part=once(part,"    for(size_t i=0;i<4;++i) if(!agrees(x[i],y[i],z[i],points[i])) return false;",
              """    for(size_t i=0;i<4;++i) if(!agrees(x[i],y[i],z[i],points[i])) {
        if constexpr(may_repair) {
            if(repair(c,x,y,z,points))return certified<false>(a,b,c);
        }
        return false;
    }""")
    tail=once(tail,"    if(!product_check::certified(a,b,answer)) return false;",
              "    if(!product_check::certified<true>(a,b,answer)) return false;")
    store(tag+"-dyadic-repair96",head+part+tail)
