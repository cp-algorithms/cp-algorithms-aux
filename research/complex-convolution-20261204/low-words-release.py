"""Prepare the standalone cubic candidates for the GCC 15.2 comparison."""
from prepare import store,work
from quarters import once

for interpolation,name in (("plain","billion-low-words"),("conditional","billion-low-words-sequential")):
    s=(work/("billion-wide-plane-"+interpolation+".cpp")).read_text()
    a=s.index("namespace cubic_fft {");head,s=s[:a],s[a:]
    line=next(t for t in s.splitlines() if t.startswith("constexpr double quotients"))
    s=once(s,line+"\n","")
    s=once(s,"constexpr uint32_t multipliers[2][2]=", """// For M=2^32 the two signed low words r,t satisfy
// x*e-r*U-t*V = 0 (mod M) on the integral plane with kernel columns U,V.
// Dividing by M lifts x/M; the output projection accounts for M squared.
// The three columns below are the real and complex embeddings of e/M,-U/M,-V/M.
constexpr uint32_t multipliers[2][2]=""")
    a=s.index("    auto real_fill=");b=s.index("    phasevector<8>",a)
    s=s[:a]+s[b:]
    s=once(s,"    real_fill.template operator()<1>(m);","""    auto real_right=[&](size_t j){return read.template operator()<1>(j).first*rw.at(j);};
    for(size_t i=0;i<h;i+=flen)m.at(i)={real_right(i),real_right(h+i)};""")
    s=once(s,"    auto complex_fill=[&]<int operand,int sign>(auto& out)","    auto complex_right=[&]<int sign>(auto& out)")
    s=once(s,"auto u=read.template operator()<operand>(i).second,v=read.template operator()<operand>(h+i).second*s;",
           "auto u=read.template operator()<1>(i).second,v=read.template operator()<1>(h+i).second*s;")
    s=once(s,"complex_fill.template operator()<1,1>(y)","complex_right.template operator()<1>(y)")
    s=once(s,"complex_fill.template operator()<1,-1>(w)","complex_right.template operator()<-1>(w)")
    store(name,head+s)
    store(name+"-raw",head+once(s,"    if(!product_check::certified(a,b,answer)) return false;",""))
