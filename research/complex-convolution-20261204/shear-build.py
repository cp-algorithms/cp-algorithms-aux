from prepare import here,work,store
from quarters import once

for tag,p in [("billion",1000000007),("regular",998244353)]:
    src=(work/(tag+"-direct.cpp")).read_text()
    if p==998244353: u,v,root,rad=(31348,3943),(3943,-31348),911660635,1
    else: u,v,root,rad=(-14333,-18945),(54529,2306),525151758,5
    assert (root*root+rad)%p==0 and all((x+root*y)%p==0 for x,y in (u,v))
    assert abs(u[0]*v[1]-u[1]*v[0])==p
    marker="            if(p < 3 || p >= (uint64_t(1) << 31) || !is_prime(p)) {return;}"
    src=once(src,marker,f"""            if (p=={p}) {{
                d={rad}; root={root}; a={u[0]}; b={u[1]}; a2={v[0]}; b2={v[1]};
                available=true; return;
            }}
"""+marker)
    store(tag+"-oriented",src)
    marker="bool dense_words(io::Reader& in, io::Writer& out, size_t n, size_t m)"
    src=once(src,marker,(here/"sheared.hpp").read_text()+"\n"+marker)
    start=src.index("    if (!centered::multiply(a,b)) {",src.index(marker))
    end=src.index("    constexpr size_t block",start)
    src=src[:start]+f"    if (!centered::multiply(a,b)) packed_fft::multiply<{p}>(a,b,length);\n"+src[end:]
    store(tag+"-packed",src)
