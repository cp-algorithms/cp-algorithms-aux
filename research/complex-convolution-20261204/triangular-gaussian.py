"""Use a triangular Gaussian representative for the two 998244353 clients."""
from prepare import here, work, store
from quarters import once

core = (here / "triangular-gaussian.hpp").read_text()
regular = (here / "regular-bounded-packed.cpp").read_text()
mark = "template<uint32_t p>\npair lift(std::span<const uint32_t> src,"
regular = once(regular, mark, core + "\n" + mark)
mark = "    auto z=linear_lift_eight<p,false>(src,i,state,basis);"
for mode in ("exact","approx"):
    enabled = "true" if mode == "exact" else "false"
    code = f"""    if constexpr (p==998244353) {{
        auto [re,im] = triangular_gaussian<{enabled}>(load(src,i),state);
        return {{re,im}};
    }}
"""
    store("regular-triangular-"+mode, once(regular, mark, code+mark))

large = (work / "large-oriented.cpp").read_text()
mark = "    size_t com_size(size_t as, size_t bs) {"
large = once(large, mark, core + "\n" + mark)
mark = "            u32x8 words{};\n            auto emit = [&]<bool wrap = false>(size_t i, i32x4 bits)"
code = """            if constexpr (stream && unit && fixed_mod) {
                if (base::mod()==998244353 && n==(1u<<24) && count%8==0) {
                    for (size_t i=0;i<count;i+=8) {
                        u32x8 input;
                        std::memcpy(&input,src+i,sizeof(input));
                        auto [re,im]=triangular_gaussian<true>(input,state);
                        if (negative) im=-im;
                        auto* out=dst+2*i+2*flen*(i>>18)*gap;
                        auto emit_half=[&]<int half>() {
                            auto convert=[](auto z) {
                                auto words=__builtin_shufflevector(z,z,4*half,4*half+1,4*half+2,4*half+3);
                                return __m256d(__builtin_convertvector(words,vftype));
                            };
                            _mm256_stream_pd(out+8*half,convert(re));
                            _mm256_stream_pd(out+8*half+4,convert(im));
                        };
                        emit_half.template operator()<0>();emit_half.template operator()<1>();
                    }
                    _mm_sfence();
                    std::fill(c.r.begin()+count/flen+(count>>18)*gap,c.r.end(),vpoint{});
                    return;
                }
            }
"""
store("large-triangular-exact",once(large,mark,code+mark))
