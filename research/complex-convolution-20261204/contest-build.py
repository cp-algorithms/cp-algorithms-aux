"""Restrict the standalone solver to transforms reachable at N,M <= 2^19."""
from prepare import work, store
from quarters import once

def small_kernel(source, prime, table_log=14):
    # Each folded fallback transform is at most 2^19. The full-size Large
    # product has another, substantially larger family of template kernels.
    assert source.count("if(n == (1 << 24)) {") == 2
    source=source.replace("if(n == (1 << 24)) {","if constexpr(false) {")
    source=once(source,"if(n>=(1<<20))A.product_blocks(B);else {A.forward();B.forward();A.multiply(B);}",
                "A.forward();B.forward();A.multiply(B);")
    source=once(source,f'shallow::apply<{prime}>("unit2",a,b);',f'shallow::two<{prime},false>(a,b);')
    assert source.count("size_t pre_evals = 1 << 16;")==2
    return source.replace("size_t pre_evals = 1 << 16;",f"size_t pre_evals = 1 << {table_log};")

def release(source, prime):
    source=small_kernel(source,prime)
    # Both maximum-size specializations of the library are unreachable here.
    import re
    pat=r"^( +)if constexpr\(false\) \{\n.*?^\1\} else \{\n(.*?)^\1\}\n"
    def ordinary(m):
        return "\n".join(line[4:] for line in m[2].splitlines())+"\n"
    source,n=re.subn(pat,ordinary,source,flags=re.M|re.S)
    assert n==2
    a=source.index("template<W P,bool Corners> void four(")
    b=source.index('\n}\n#include <unistd.h>',a)
    return source[:a]+source[b:]

if __name__=="__main__":
    for tag,prime in [("billion",1000000007),("regular",998244353)]:
        source=(work/(tag+"-direct.cpp")).read_text()
        store(tag+"-contest",small_kernel(source,prime))
        store(tag+"-bounded",release(source,prime))
        if tag=="regular":
            store(tag+"-bounded-packed",release((work/(tag+"-packed.cpp")).read_text(),prime))
