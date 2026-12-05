"""Separate native rotation error from the cubic embedding and final projection."""
import mpmath as mp
from prepare import work,store
from quarters import once
mp.mp.dps=65
tc=next(t for t in mp.polyroots([1,1,0,1])if mp.im(t)>0)
true_angle=mp.nstr(2*mp.arg(tc),40)+"L"
src=(work/"billion-cubic-control-fold.cpp").read_text()
cut=src.index("template<int Phase> struct phasevector")
left,phase=src[:cut],src[cut:]
def quality(s):
    start=s.index("                res[i] = polar<ftype>",s.index("static constexpr std::array<point, 32> roots"))
    end=s.index("\n",start)
    s=s[:start]+"""                const long double theta=(Phase==7 ? ANGLE : std::numbers::pi_v<long double>*Phase/2)/(1ull<<(i-2));
                res[i]={double(std::cos(theta)),double(std::sin(theta))};""".replace("ANGLE",true_angle)+s[end:]
    return s
def true_table(s):
    old="            res[n] = polar<ftype>(1., std::numbers::pi * ftype(eval_args[n]) / ftype(4 * std::bit_floor(n)));"
    return once(s,old,"""            long double angle=std::numbers::pi_v<long double>*eval_args[n]/(4*std::bit_floor(n));
            res[n]={double(std::cos(angle)),double(std::sin(angle))};""")
def no_shear(s):
    mark="if(length>=shear_min<fixed>)run.template operator()<true>();else run.template operator()<false>();"
    return once(s,mark,"run.template operator()<false>();")
def calibrated(s):
    old="                    }else {\n                        point e=k<pre_evals?evalp[k]:extra[k-pre_evals];point rt=roots[log_n+5-log_length]*e;"
    new="""                    }else {
                        // The rotation is constant across this entire butterfly.
                        long double theta=std::numbers::pi_v<long double>*(k?eval_arg(k):0)/(4*std::bit_floor(std::max(k,size_t(1))));
                        theta+=(Phase==7 ? ANGLE : std::numbers::pi_v<long double>*Phase/2)/(1ull<<(log_n+3-log_length));
                        point rt{double(std::cos(theta)),double(std::sin(theta))};""".replace("ANGLE",true_angle)
    return once(s,old,new)
store("billion-cubic-plain-rotations",left+no_shear(phase))
accurate=true_table(left)+quality(phase)
accurate=accurate.replace("size_t pre_evals = 1 << 14;","size_t pre_evals = 1 << 15;")
store("billion-cubic-precise-table",accurate)
plain=true_table(left)+no_shear(quality(phase))
store("billion-cubic-precise-plain",plain.replace("size_t pre_evals = 1 << 14;","size_t pre_evals = 1 << 15;"))
store("billion-cubic-oracle-rotations",true_table(left)+calibrated(quality(phase)))
