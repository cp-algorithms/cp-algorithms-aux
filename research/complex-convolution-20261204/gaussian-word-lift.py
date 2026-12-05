"""Screen the Gaussian low-word representation on both 998244353 tasks."""
from prepare import here, store
from quarters import once

kernel = (here / "gaussian-word-lift.hpp").read_text()
regular = (here / "regular-bounded-packed.cpp").read_text()
i = regular.index("// Two integer shears", regular.index("namespace packed_fft {"))
j = regular.index("template<int hi> vftype as_double", i)
regular = regular[:i] + kernel + """
template<uint32_t p> u32x8 encode(pair z) {
    static_assert(p==998244353);
    return (u32x8(z.re)&65535)|(u32x8(z.im)<<16);
}
template<uint32_t p> pair decode(u32x8 w) {
    return {lanes(w<<16)>>16,lanes(w)>>16};
}
template<uint32_t p>
pair lift(std::span<const uint32_t> src,size_t i,u64x4&,typename quadratic<modint<p>>::lattice const&) {
    if(i>=src.size())return {lanes{},lanes{}};
    auto [re,im]=gaussian_word_lift(load(src,i));
    return {re,im};
}
""" + regular[j:]
store("regular-gaussian-words", regular)

large = (here / "large-centered-short.cpp").read_text()
mark = "    size_t com_size(size_t as, size_t bs) {"
large = once(large, mark, kernel+"\n"+mark)
start = "            u32x8 words{};\n            auto emit = [&]<bool wrap = false>(size_t i, i32x4 bits)"
large = once(large, start, """            if constexpr(stream && unit && fixed_mod) {
                if(base::mod()==998244353 && n==(1u<<24) && count==n) {
                    for(size_t i=0;i<count;i+=8) {
                        u32x8 x;std::memcpy(&x,src+i,sizeof(x));
                        auto [re,im]=gaussian_word_lift(x);
                        if(negative)im=-im;
                        auto* out=dst+2*i+2*flen*(i>>18)*gap;
                        auto write=[&]<int half>() {
                            auto as_double=[](auto z) {
                                auto w=__builtin_shufflevector(z,z,4*half,4*half+1,4*half+2,4*half+3);
                                return __m256d(__builtin_convertvector(w,vftype));
                            };
                            _mm256_stream_pd(out+8*half,as_double(re));
                            _mm256_stream_pd(out+8*half+4,as_double(im));
                        };
                        write.template operator()<0>();write.template operator()<1>();
                    }
                    _mm_sfence();
                    return;
                }
            }
""" + start)
store("large-gaussian-words", large)

# The general Large solver chooses either square root of -1 in init().
# The signed-word construction above uses the particular root 911660635.
oriented = once(large, "                        if(negative)im=-im;",
                "                        if(negative!=(root!=911660635))im=-im;")
store("large-gaussian-words-oriented", oriented)

# Turn a deterministic representative into the usual centered stochastic
# representative. Its two coordinates in the orthogonal kernel basis both
# belong to (-1,1), so rounding either one takes two comparisons.
stochastic = (here / "gaussian-word-center.hpp").read_text()
reg = once(regular, kernel, kernel + stochastic)
reg = once(reg, "size_t i,u64x4&,typename", "size_t i,u64x4& state,typename")
reg = once(reg, "auto [re,im]=gaussian_word_lift(load(src,i));",
           "auto [re,im]=gaussian_word_center(load(src,i),state);")
reg = once(reg, "return (u32x8(z.re)&65535)|(u32x8(z.im)<<16);",
           "return (u32x8(z.re+(z.im>>3))&65535)|(u32x8(z.im)<<16);")
reg = once(reg, "return {lanes(w<<16)>>16,lanes(w)>>16};",
           "auto im=lanes(w)>>16;return {(lanes(w<<16)>>16)-(im>>3),im};")
store("regular-gaussian-words-centered", reg)
large = once(oriented, "auto [re,im]=gaussian_word_lift(x);",
             "auto [re,im]=gaussian_word_center(x,state);")
large = once(large, kernel, kernel + stochastic)
store("large-gaussian-words-centered", large)
