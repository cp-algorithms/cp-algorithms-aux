"""Use one small-coefficient lookup for the first Gaussian representative."""
from prepare import here,work,store
from quarters import once
s=(work/"regular-word-exact.cpp").read_text()
start=s.index("template<uint32_t p,bool exact> digits read(",s.index("namespace word_lift {"))
end=s.index("template<int half> vftype convert(",start)
s=s[:start]+(here/"gaussian-table.hpp").read_text()+s[end:]
for bits,exact in ((14,True),(14,False),(15,False)):
    mode=str(exact).lower()
    src=once(s,"word_lift::read<p,true>(src,i,state)",f"word_lift::table_lift<{bits},{mode}>(src,i,state)")
    if not exact:
        src=once(src,"    else z.re+=z.im>>3;","")
        src=once(src,"    else z.re-=z.im>>3;","")
    store(f"regular-table-{bits}-"+("stochastic" if exact else "control"),src)
