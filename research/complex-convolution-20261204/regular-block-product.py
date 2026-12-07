"""998244353 release: the existing in-cache paired transform (product_blocks) for the three cubic products (port of cubic-block-product.py)."""
from prepare import work, store
from quarters import once

one = "auto product=[](auto& a,auto& b){a.forward();b.forward();a.multiply(b);};"
for name in ("regular-half-cubic-padded-short", "regular-half-cubic-conditional-padded-raw"):
    s = (work / (name + ".cpp")).read_text()
    start = s.index("namespace cubic_fft {")
    for method, phases in [("all", "true"), ("complex", "phase!=2"), ("real", "phase==2")]:
        update = f"""auto product=[]<int phase>(phasevector<phase>& a,phasevector<phase>& b) {{
        if constexpr({phases}) {{
            if(a.size()>=(1u<<17)) {{a.product_blocks(b);return;}}
        }}
        a.forward();b.forward();a.multiply(b);
    }};"""
        store(name.replace("regular-half-cubic", "regular-blocks-" + method + "-cubic"), s[:start] + once(s[start:], one, update))
