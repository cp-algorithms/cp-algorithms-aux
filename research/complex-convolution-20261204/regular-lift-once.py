"""998244353 cubic: form both complex inputs of the right operand in one pass (a fifth spectrum buffer)."""
from prepare import store, work
from quarters import once

base = "regular-half-cubic-padded-short"
s = (work / (base + ".cpp")).read_text()
old = """    cmplx_fill.template operator()<1,1>(y,w);
    product(x,y);y.r.swap(w.r);
    cmplx_fill.template operator()<1,-1>(y,w);product(z,w);
"""
assert old in s
# Variant A: one complex pass writes y and w; w is fresh storage.
a = once(s, old, """    w.r.resize(h/flen);
    cmplx_fill.template operator()<1,0>(y,w);
    product(x,y);product(z,w);
""")
store("regular-lift-once-cubic-padded-short", a)

# Variant B: complex products first, then the real product in the two freed spectra.
# Each operand is read twice (complex parts, then real parts) and no fifth buffer is needed.
head = """    phasevector<2> l(0),m(0);
    l.r.resize(h/flen);m.r.resize(h/flen);
"""
b = once(s, head, "    phasevector<2> l(0),m(0);\n")
b = once(b, "    x.r.resize(h/flen);z.r.resize(h/flen);\n", "    x.r.resize(h/flen);z.r.resize(h/flen);y.r.resize(h/flen);w.r.resize(h/flen);\n")
b = once(b, """        auto [r,u]=read.template operator()<0>(i);
        auto [t,v]=read.template operator()<0,true>(h+i);
        auto weight_real=rw.at(i);
        l.at(i)={r*weight_real,t*weight_real};
        auto weight=cw.at(i);""", """        auto u=read.template operator()<0>(i).second,v=read.template operator()<0,true>(h+i).second;
        auto weight=cw.at(i);""")
b = once(b, """    real_fill.template operator()<1>(m);
    auto product=[](auto& a,auto& b){a.forward();b.forward();a.multiply(b);};
    product(l,m);m.r.swap(y.r);
""", "    auto product=[](auto& a,auto& b){a.forward();b.forward();a.multiply(b);};\n")
b = once(b, old, """    cmplx_fill.template operator()<1,0>(y,w);
    product(x,y);product(z,w);
    // Both right-hand spectra are consumed; the real product reuses their storage.
    l.r.swap(y.r);m.r.swap(w.r);
    real_fill.template operator()<0>(l);
    real_fill.template operator()<1>(m);
    product(l,m);m.r.swap(w.r);
""")
store("regular-lift-order-cubic-padded-short", b)
