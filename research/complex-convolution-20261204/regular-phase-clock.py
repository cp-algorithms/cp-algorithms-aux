"""Instrumented copy of the 998244353 release: rdtsc marks between phases, totals printed to stderr (diagnosis only)."""
from prepare import work, store
from quarters import once

s = (work / "regular-half-cubic-padded-short.cpp").read_text()
names = ["parse","fill_a","fill_b_real","fwd_l","fwd_m","prod_lm","fill_b_c1","fwd_x","fwd_y","prod_xy","fill_b_c2","fwd_z","fwd_w","prod_zw","interp","check","format","other"]
prof = """#include <x86intrin.h>
#include <cstdio>
namespace prof {
inline unsigned long long last=0, t[32];
inline const char* names[]={%s};
inline void mark(int id){unsigned long long now=__rdtsc(); if(last) t[id]+=now-last; last=now;}
struct dump{~dump(){for(int i=0;i<%d;i++)std::fprintf(stderr,"%%s %%llu\\n",names[i],t[i]);}};
inline dump at_exit;
}
""" % (",".join('"%s"' % n for n in names), len(names))
s = prof + s
I = {n: i for i, n in enumerate(names)}
M = lambda n: f"prof::mark({I[n]});"
start = s.index("namespace cubic_fft {")
h, c = s[:start], s[start:]
c = once(c, "        x.at(i)=(u+v)*weight;z.at(i)=(u-v)*weight;\n    }\n", "        x.at(i)=(u+v)*weight;z.at(i)=(u-v)*weight;\n    }\n    " + M("fill_a") + "\n")
c = once(c, "    real_fill.template operator()<1>(m);\n", "    real_fill.template operator()<1>(m);" + M("fill_b_real") + "\n")
c = once(c, "auto product=[](auto& a,auto& b){a.forward();b.forward();a.multiply(b);};",
         "auto product=[](auto& a,auto& b,int k){a.forward();prof::mark(k);b.forward();prof::mark(k+1);a.multiply(b);prof::mark(k+2);};")
c = once(c, "product(l,m);", f"product(l,m,{I['fwd_l']});")
c = once(c, "cmplx_fill.template operator()<1,1>(y,w);\n    product(x,y);",
         "cmplx_fill.template operator()<1,1>(y,w);" + M("fill_b_c1") + f"\n    product(x,y,{I['fwd_x']});")
c = once(c, "cmplx_fill.template operator()<1,-1>(y,w);product(z,w);",
         "cmplx_fill.template operator()<1,-1>(y,w);" + M("fill_b_c2") + f"product(z,w,{I['fwd_z']});")
c = once(c, "    answer=answer.first(2*n-1);\n", "    answer=answer.first(2*n-1);" + M("interp") + "\n")
c = once(c, "    if(!product_check::certified(a,b,answer)) return false;\n",
         "    if(!product_check::certified(a,b,answer)) return false;\n    " + M("check") + "\n")
c = once(c, "    read(a);\n    read(b);\n", "    prof::mark(0);prof::last=0;prof::mark(0);read(a);\n    read(b);" + M("parse") + "\n")
c = once(c, "    const uint32_t* values = result.empty() ? a.data() : result.data();",
         M("other") + "\n    const uint32_t* values = result.empty() ? a.data() : result.data();")
c = once(c, "    return true;\n}\n\n\nint main()", "    " + M("format") + "\n    return true;\n}\n\n\nint main()")
store("regular-phase-clock", h + c)
