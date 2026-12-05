"""Build the tiled FFT's factor rotation table once in traversal order."""
from prepare import here, store
from quarters import once

base = (here/"large-unwrapped-release-input.cpp").read_text()
start = base.index("        static void prepare_factor_roots()")
end = base.index("        static void prepare_shear_roots()",start)
generator = """        static void prepare_factor_roots() {
            constexpr size_t n=1<<24;
            if(!factor_roots.empty())return;
            factor_roots.reserve((n/16-1)/3);
            for(size_t len=n;len>=shear_min<n>;len/=4) {
                size_t count=n/len;
                point factor=roots[29-std::countr_zero(len)];
                for(size_t k=0;k<count;++k) {
                    point w=factor*(k<pre_evals?evalp[k]:extra[k-pre_evals]);
                    if(k&1)w={imag(w),-real(w)};
                    const double s=imag(w),c=real(w);
                    factor_roots.push_back({VALUES});
                }
            }
        }

"""
source = base[:start]+generator.replace("VALUES","s,s/(1+c),2*s*c,s/c,c")+base[end:]
store("large-root-emplace",source)
source = once(source, "factor_roots.push_back({s,s/(1+c),2*s*c,s/c,c});", "factor_roots.push_back({s,s/(1+c),s/c,c});")
assert source.count("big_vector<std::array<double,5>>") == 2
source = source.replace("big_vector<std::array<double,5>>", "big_vector<std::array<double,4>>")
source = once(source, "v1={vz,vz+c[0]};t1=vz+c[1];v2={vz,vz+c[2]};t2=vz+c[3];",
              "v1={vz,vz+c[0]};t1=vz+c[1];v2={vz,vz+2*c[0]*c[3]};t2=vz+c[2];")
source = once(source, "cosine=vz+c[4];tangent=vz+c[3];", "cosine=vz+c[3];tangent=vz+c[2];")
store("large-four-root-values",source)

# Compare all reconstructed constants, including the sine derived in the
# four-value layout, with the actual table used by the accepted binary's source.
check = """        static void compare_factor_roots() {
            constexpr size_t n=1u<<24;
            prepare_roots(n/16);
            prepare_factor_roots();
            size_t entries=0, different=0, sign_zero=0;
            double max_error=0;
            for(size_t len=n;len>=shear_min<n>;len/=4) {
                size_t count=n/len;
                auto factor=roots[29-std::countr_zero(len)];
                for(size_t k=0;k<count;++k) {
                    point w=factor*(k<pre_evals?evalp[k]:extra[k-pre_evals]);
                    if(k&1)w={imag(w),-real(w)};
                    const double s=imag(w),c=real(w);
                    std::array<double,5> test{s,s/(1+c),2*s*c,s/c,c};
                    const auto& previous=factor_roots[(count-1)/3+k];
                    for(size_t j=0;j<5;++j) {
                        ++entries;
                        if(previous[j]!=test[j]) ++different;
                        else if(std::signbit(previous[j])!=std::signbit(test[j])) ++sign_zero;
                        max_error=std::max(max_error,std::abs(previous[j]-test[j]));
                    }
                }
            }
            std::printf("%zu %zu %zu %.17g\\n",entries,different,sign_zero,max_error);
        }
"""
mark = "        static const std::array<point, pre_evals> evalp;\n"
probe = once(base,mark,mark+check)
probe = probe[:probe.rindex("int main() {")] + "int main(){cp_algo::math::fft::cvector::compare_factor_roots();}\n"
store("large-root-values-probe",probe)
