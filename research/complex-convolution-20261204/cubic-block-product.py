"""Use the existing in-cache paired transform for the three products in the cubic ring."""
from prepare import work,store
from quarters import once

for name in ("billion-packed-cubic","billion-packed-cubic-three","regular-cubic-plane-four-batched-difference"):
    s=(work/(name+".cpp")).read_text()
    start=s.index("namespace cubic_fft {")
    one="auto product=[](auto& left,auto& right) {left.forward();right.forward();left.multiply(right);};"
    for method,phases in [("all","true"),("complex","phase!=2"),("real","phase==2")]:
        update=f"""auto product=[]<int phase>(phasevector<phase>& left,phasevector<phase>& right) {{
        if constexpr({phases}) {{
            if(left.size()>=(1u<<17)) {{left.product_blocks(right);return;}}
        }}
        left.forward();right.forward();left.multiply(right);
    }};"""
        result=s[:start]+once(s[start:],one,update)
        stem=name+"-blocks-"+method
        store(stem,result)
        if name=="billion-packed-cubic-three" and method=="all":
            check="    if(!product_check::certified(a,b,answer)) return false;"
            store(stem+"-unchecked",result[:start]+once(result[start:],check,""))
