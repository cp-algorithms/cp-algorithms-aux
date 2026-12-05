"""Check sparse cubic rounding errors in two modular moments of each coefficient class."""
from prepare import here, work, store
from quarters import once

for name in ("regular-cubic-plane-four-batched","regular-field-negative","billion-packed-cubic"):
    raw = (work / (name + ".cpp")).read_text()
    start = raw.index("namespace cubic_fft {")
    front, body = raw[:start], raw[start:]
    marker = "template<class Words> bool multiply(Words& a,Words const& b)"
    body = once(body, marker, (here/"sparse-repair.hpp").read_text()+"\n"+marker)
    check = "if(!product_check::certified(a,b,answer)) return false;"
    for width in [127,257]:
        repair=f"repair_sparse<{width}>(a,b,answer)"
        s=once(body,check,f"if(!{repair} || !product_check::certified(a,b,answer)) return false;")
        stem=name+"-repair-"+str(width)
        store(stem,front+s)
        # Diagnostic output counts any failed or incomplete repair against an NTT reference.
        store(stem+"-raw",front+once(body,check,repair+";"))
