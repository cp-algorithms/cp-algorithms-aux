"""Eight short complex products, with modular projection after each four-way inverse."""
from prepare import here, published, store, work
from quarters import once

body=(here/"eighths.hpp").read_text()
for tag,p in [("regular",998244353),("billion",1000000007)]:
    base=published("convolution_mod_1000000007","adamant") if tag=="billion" else (work/"regular-quarters.cpp").read_text()
    marker='#line 6 ".verify-helper/cache/fft-shallow-roots-20260922-nnenmcu8/fused/prefix-107.cpp"'
    source=once(base,marker,body+"\n"+marker)
    marker=f"    if (shallow::linear_product<{p}>(a,b)) return;"
    source=once(source,marker,f"    if (eighths::multiply<{p}>(a,b)) return;\n"+marker)
    store(tag+"-eight-phases",source)
