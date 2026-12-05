"""Measure ordinary rotations and directly rounded unit-phase weights separately."""
from prepare import work,store
from quarters import once

base=(work/"billion-packed-cubic-unit-phase.cpp").read_text()
def direct(s):
    a=s.index("struct complex_weights {")
    b=s.index("template<class Words> bool multiply(",a)
    return s[:a]+"""struct complex_weights {
    static constexpr size_t block=256;
    std::vector<vpoint> values;
    complex_weights(size_t n,double log_radius,double angle):values(n/(2*flen)) {
        using wide=std::complex<long double>;
        const wide step=std::exp(wide(log_radius,angle)/static_cast<long double>(n));
        for(size_t start=0;start<n/2;start+=block) {
            auto w=std::exp(wide(log_radius,angle)*(static_cast<long double>(start)/n));
            for(size_t j=start;j<start+block;++j) {
                auto& v=values[j/flen];
                real(v)[j%flen]=double(w.real());
                imag(v)[j%flen]=double(w.imag());
                w*=step;
            }
        }
    }
    vpoint at(size_t j) const {return values[j/flen];}
};
"""+s[b:]

for label,s in [("ordinary",base),("direct",direct(base))]:
    a=s.index("template<int Phase> struct phasevector")
    head,body=s[:a],s[a:]
    body=once(body,"if(Phase==2 && length>=shear_min<fixed>)","if(false && length>=shear_min<fixed>)")
    start=body.index("namespace cubic_fft {")
    early,late=body[:start],body[start:]
    for mark in ["cvector l(0),m(0);","cvector x(0),y(0);","cvector z(0),w(0);"]:
        late=once(late,mark,mark.replace("cvector","phasevector<2>"))
    name="billion-unit-"+label
    store(name,head+early+late)
    store(name+"-raw",head+early+once(late,"    if(!product_check::certified(a,b,answer)) return false;",""))
