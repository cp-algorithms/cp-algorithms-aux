"""Test an exact word-size quotient with the 21 ms source's packed Gaussian layout."""
from prepare import here, store, work
from quarters import once

s=(work/"regular-word-exact.cpp").read_text()
a=s.index("template<uint32_t p,bool exact> digits read(",s.index("namespace word_lift {"))
b=s.index("template<int half> vftype convert(",a)
s=s[:a]+(here/"gaussian-integer.hpp").read_text()+s[b:]
for grid in ("false","true"):
    source=once(s,"word_lift::read<p,true>(src,i,state)",f"word_lift::integer_gaussian<{grid}>(src,i,state)")
    store("regular-integer-"+("grid" if grid=="true" else "full"),source)
