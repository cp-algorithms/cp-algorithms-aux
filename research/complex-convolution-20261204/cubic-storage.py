"""Compare the same three short complex products with four and six live spectra."""
from prepare import here,work,store
from quarters import once

for tag in ("billion","regular"):
    s=(work/(tag+"-cubic-split-control.cpp")).read_text()
    head,phase=s.split("template<int Phase> struct phasevector")
    old="if(length>=shear_min<fixed>)run.template operator()<true>();else run.template operator()<false>();"
    phase=once(phase,old,old.replace("length>=", "Phase==2 && length>="))
    s=head+"template<int Phase> struct phasevector"+phase
    marker="template<class Words> bool multiply(Words& a,Words const& b) {\n    size_t n=a.size(),h=n/2;"
    start=s.index("template<int operand>\nvoid fill_split(")
    end=s.index(marker,start)
    k=s[start:end]
    assert "fill_split" in k
    check="if(!product_check::certified(a,b,answer)) return false;"
    close="    answer.resize(2*n-1);\n    \n    a.swap(answer);return true;"
    def checked(code):
        return once(code,close,close.replace("    \n","    "+check+"\n"))
    if tag=="regular":store(tag+"-cubic-split-complex-plain",s)
    store(tag+"-cubic-split-verified",checked(s))
    s=s[:start]+(here/"cubic-four-buffers.hpp").read_text()+"\n"+s[end:]
    a=s.index("    phasevector<2> l(0),m(0);",start)
    b=s.index("    weights ir(n,-log_real)",a)
    s=s[:a]+"""    spectrum_vector right(h/flen);
    weights rw(n,log_real),cw(n,log_complex);
    auto product=[&]<int branch>(phasevector<branch>& out,weights const& scale) {
        phasevector<branch> partner(0);
        partner.r.swap(right);out.r.resize(h/flen);
        fill_one<0,branch>(a,out.r,scale);fill_one<1,branch>(b,partner.r,scale);
        out.forward();partner.forward();out.multiply(partner);
        partner.r.swap(right);
    };
    phasevector<2> l(0);phasevector<8> x(0);phasevector<9> z(0);
    product(l,rw);product(x,cw);product(z,cw);
"""+s[b:]
    store(tag+"-cubic-four-control",s)
    store(tag+"-cubic-four-verified",checked(s))
