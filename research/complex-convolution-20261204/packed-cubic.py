"""Use four spectra and the regular-size overlap-add path in one standalone client."""
from prepare import work,store
from quarters import once

s=(work/"billion-cubic-plane-four.cpp").read_text()
start=s.index("constexpr double embed[2][2][3]=")
s=s[:start]+s[s.index("\n",start)+1:]
start=s.index("template<int operand> std::pair<vftype,vpoint> lift(u32x4 w)")
end=s.index("template<size_t j> u32x8 project_three(",start)
s=s[:start]+s[end:]
start=s.index("template<int operand>\nvoid fill_split(",s.index("namespace cubic_fft {"))
end=s.index("template<class Words> bool multiply(",start)
s=s[:start]+s[end:]
s=once(s,"auto cmplx_fill=[&]<int operand,int sign>(auto& out,auto& other)","auto complex_fill=[&]<int operand,int sign>(auto& out)")
s=once(s,"            if constexpr(sign>=0)out.at(i)=(u+v)*scale;\n            if constexpr(sign<=0)other.at(i)=(u-v)*scale;",
       "            if constexpr(sign==1)out.at(i)=(u+v)*scale;\n            else out.at(i)=(u-v)*scale;")
start=s.index("    if constexpr(false) {",s.index("auto complex_fill="))
end=s.index("    weights ir(n,-log_real)",start)
s=s[:start]+"""    complex_fill.template operator()<0,1>(x);
    complex_fill.template operator()<1,1>(y);
    product(x,y);y.r.swap(w.r);
    complex_fill.template operator()<0,-1>(z);
    complex_fill.template operator()<1,-1>(w);
    product(z,w);
"""+s[end:]
short=(work/"billion-unequal-block-8192.cpp").read_text()
marker="    if(small<64 || has_short_tail(a.size(),b.size())"
guard=short[short.index("    if(small>=64 && small<=2048 && large>="):short.index(marker)]
s=once(s,marker,guard+marker)
s=once(s,"constexpr size_t length = 1 << 15;","constexpr size_t length = 8192;")
store("billion-packed-cubic",s)
start=s.index("namespace cubic_fft {")
check="    if(!product_check::certified(a,b,answer)) return false;"
store("billion-packed-cubic-unchecked",s[:start]+once(s[start:],check,""))
