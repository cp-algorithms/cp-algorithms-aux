"""Specialize the existing quarter transform, with an optional shared rotation table."""
import sys
from prepare import here, published, store, work
from quarters import once


def specialize(src, table, cubic=False):
    cut = src.index("template<int Phase> struct phasevector")
    before, phase = src[:cut], src[cut:]
    marker="        void product_blocks(phasevector& b) {"
    method="""        template<size_t n> void fixed_quarter(phasevector& b) {
            static_assert(std::has_single_bit(n) && !(std::countr_zero(n)&1) && n/16<=pre_evals);
            PREPARE
            transform<false,n,n,-1,true>(n,false,0,n);
            b.template transform<false,n,n,-1,true>(n,false,0,n);
            dot_fused16<n>(b,0,n);
            transform<true,n,n,-1,true>(n,false,0,n);
        }
"""
    setup="prepare_fixed_quarter_roots<n>();" if table else ""
    if cubic and table:setup="if constexpr(Phase==2)"+setup
    method=method.replace("PREPARE",setup)
    phase=once(phase,marker,method+marker)
    if table:
        at=phase.index("        static void prepare_shear_roots()")
        end=phase.index("        static inline big_vector<point> extra;",at)
        existing=phase[at:end]
        new=once(existing, "static void prepare_shear_roots()", "template<size_t n> static void prepare_fixed_quarter_roots()")
        new=once(new,"            constexpr size_t n=1<<24;\n","")
        new=new.replace("shear_roots","quarter_rotations<n>")
        new=once(new,"(n/16-1)/3","(4*(n/shear_min<n>)-1)/3")
        new=once(new,"roots[29-std::countr_zero(len)]","roots[std::countr_zero(n)+5-std::countr_zero(len)]")
        phase=phase[:at]+"""        template<size_t n> static inline big_vector<std::array<point,3>> quarter_rotations;
"""+new+phase[at:]
        marker="if constexpr(shear && fixed==(1<<24)) {"
        phase=once(phase,marker,"""if constexpr(shear && fixed==(1<<18)) {
                        auto const& c=quarter_rotations<fixed>[((n>>log_length)-1)/3+k];
                        v1={vz,inverse?vz-real(c[0]):vz+real(c[0])};
                        v2={vz,inverse?vz-real(c[1]):vz+real(c[1])};
                        v3={vz,inverse?vz-real(c[2]):vz+real(c[2])};
                        t1=inverse?vz-imag(c[0]):vz+imag(c[0]);
                        t2=inverse?vz-imag(c[1]):vz+imag(c[1]);
                        t3=inverse?vz-imag(c[2]):vz+imag(c[2]);
                    } else """+marker)
    if cubic:
        phase=once(phase,"    auto product=[](auto& a,auto& b){a.forward();b.forward();a.multiply(b);};",
                   """    auto product=[](auto& a,auto& b) {
        if(a.size()==(1u<<18))a.template fixed_quarter<1u<<18>(b);
        else {a.forward();b.forward();a.multiply(b);}
    };""")
    else:
        phase=once(phase,"    x.forward(); y.forward(); x.multiply(y);",
                   "    if (x.size()==(1u<<18)) x.template fixed_quarter<1u<<18>(y);\n"
                   "    else { x.forward(); y.forward(); x.multiply(y); }")
    return before+phase


if __name__ == "__main__":
    if sys.argv[1:]==["--low-words"]:
        for table in (False,True):
            name="billion-low-fixed-roots" if table else "billion-low-fixed-size"
            candidate=specialize((here/"billion-low-words.cpp").read_text(),table,cubic=True)
            store(name,candidate)
            store(name+"-raw",once(candidate,"    if(!product_check::certified(a,b,answer)) return false;",""))
        sys.exit()
    for tag,src in [("billion",published("convolution_mod_1000000007","adamant")),
                    ("regular",(work/"regular-quarters.cpp").read_text())]:
        for table in (False,True):
            store(tag+("-quarter-roots" if table else "-fixed-quarter"), specialize(src,table))
