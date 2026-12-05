"""Interpolate from the difference of the real embeddings and the imaginary component."""
import mpmath as mp
from prepare import work,store
from quarters import once

mp.mp.dps=70
c=next(t for t in mp.polyroots([1,1,0,1]) if t.imag>0)
for name in ("billion-packed-cubic","regular-cubic-plane-four-batched"):
    source=(work/(name+".cpp")).read_text()
    start=source.index("        for(size_t j=0;j<3;++j) raw[j]=r*interp",source.index("namespace cubic_fft {"))
    end=source.index("        return std::array{centered::residue",start)
    common="""        auto delta=r-real(c);
        raw[0]=real(c)+(delta*interp[0][0]+imag(c)*interp[0][2]);
        raw[2]=delta*interp[2][0]+imag(c)*interp[2][2];
"""
    identity="        static_assert(interp[1][0]==-interp[1][1] && interp[2][0]==-interp[2][1]);\n"
    factored="        raw[1]=delta*interp[1][0]+imag(c)*interp[1][2];\n"
    triangular=f"""        // Im(z0+t*z1+t^2*z2) = Im(t)*(z1+2*Re(t)*z2).
        raw[2]=round(raw[2]);
        raw[1]=imag(c)*{float(1/c.imag).hex()}-raw[2]*{float(2*c.real).hex()};
"""
    for method,delta in [("difference",factored),("triangular",triangular)]:
        changed=source[:start]+identity+common+delta+source[end:]
        base=name+"-"+method
        store(base,changed)
        k=changed.index("namespace cubic_fft {")
        store(base+"-raw",changed[:k]+once(changed[k:],"    if(!product_check::certified(a,b,answer)) return false;",""))
