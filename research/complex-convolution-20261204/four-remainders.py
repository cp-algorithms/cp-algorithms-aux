"""Keep the four independent challenges and combine their reads of the input."""
from prepare import here,work,store
from quarters import once

def batched(s):
    a=s.index("bool agrees(auto const& a,auto const& b,auto const& c,uint32_t s)")
    b=s.index("    std::array<unsigned __int128,2*block> product{};",a)
    s=s[:a]+(here/"four-remainders.hpp").read_text()+"""
bool agrees(remainder const& x,remainder const& y,remainder const& z,uint32_t s) {
"""+s[b:]
    s=once(s,"    for(uint64_t word:words) if(!agrees(a,b,c,1+word%(prime-1))) return false;","""    std::array<uint32_t,4> points;
    for(size_t i=0;i<4;++i) points[i]=1+words[i]%(prime-1);
    auto x=fold_four(a,points),y=fold_four(b,points),z=fold_four(c,points);
    for(size_t i=0;i<4;++i) if(!agrees(x[i],y[i],z[i],points[i])) return false;""")
    return s

if __name__ == "__main__":
    for name in ("billion-bounded","billion-cubic-split-verified","regular-bounded-packed","regular-cubic-plane-four"):
        store(name+"-batched",batched((work/(name+".cpp")).read_text()))
