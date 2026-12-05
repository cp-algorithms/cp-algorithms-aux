from prepare import here,store,work
from quarters import once

for tag,p,src in [("billion",1000000007,"billion-direct-fixed"),("regular",998244353,"regular-direct")]:
    original=(work/(src+".cpp")).read_text()
    marker='#line 6 ".verify-helper/cache/fft-shallow-roots-20260922-nnenmcu8/fused/prefix-107.cpp"'
    code=once(original,marker,(here/"symmetric-quarters.hpp").read_text()+"\n"+marker)
    for cache in (False,True):
        marker="if (!centered::multiply(a,b)) {"
        candidate=once(code,marker,f"if (!centered::multiply(a,b) && !digit_quarters::multiply<{p},{str(cache).lower()}>(a,b)) {{")
        store(tag+("-digit-cache" if cache else "-digit-replay"),candidate)
