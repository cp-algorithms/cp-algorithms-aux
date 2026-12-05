"""Reuse forward()'s transform specialization for the in-cache multiplication."""
from prepare import store,work

name = "billion-packed-cubic-three-blocks-all"
source = (work / (name + ".cpp")).read_text()
start = source.index("        void product_blocks(phasevector& b)")
end = source.index("    private:",start)
method = source[start:end]
assert method.count(",0,0,2,true>") == method.count(",0,0,0,true>") == 3
method = method.replace(",0,0,2,true>(n,false,offset,part)",",0,0,-1,true>(n,false,offset,part,2)")
method = method.replace(",0,0,0,true>(n,false,pos,block)",",0,0,-1,true>(n,false,pos,block)")
assert ",0,0,2,true>" not in method and ",0,0,0,true>" not in method
store(name + "-shared",source[:start]+method+source[end:])
