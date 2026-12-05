"""Pack unmodified Gaussian coordinates using positively or negatively correlated rounding."""
from prepare import here, store
from quarters import once

base=(here/"regular-bounded-packed.cpp").read_text()
start=base.index("namespace packed_fft {")
head,body=base[:start],base[start:]
a=body.index("// Two integer shears")
b=body.index("template<int hi> vftype as_double",a)
arithmetic=(here/"gaussian-corners.hpp").read_text()
replacement="""template<uint32_t p> u32x8 encode(pair z) {
    static_assert(p==998244353);
    return (u32x8(z.re)&65535)|(u32x8(z.im)<<16);
}
template<uint32_t p> pair decode(u32x8 w) {
    return {lanes(w<<16)>>16,lanes(w)>>16};
}
""" + arithmetic + """
template<uint32_t p>
pair lift(std::span<const uint32_t> src,size_t i,u64x4& state,typename quadratic<modint<p>>::lattice const&) {
    if(i>=src.size())return {lanes{},lanes{}};
    state^=state<<13;state^=state>>7;state^=state<<17;
    auto raw=u32x8(state);
    auto draw=__builtin_shufflevector(raw,raw,0,2,4,6,1,3,5,7);
    THRESHOLD
    auto [re,im]=gaussian_corners(load(src,i),threshold);
    return {re,im};
}
"""
full="""auto mod=_mm256_set1_epi32(p);
    auto even=u64x4(_mm256_mul_epu32(__m256i(draw),mod));
    auto odd=u64x4(_mm256_mul_epu32(__m256i(u64x4(draw)>>32),mod));
    auto threshold=u32x8((even>>32)|(odd&0xffffffff00000000ULL));"""
grid="auto threshold=(draw>>9)*119+59;"
for tag,line in (("full",full),("grid",grid)):
    store("regular-corners-"+tag,head+body[:a]+once(replacement,"THRESHOLD",line)+body[b:])
