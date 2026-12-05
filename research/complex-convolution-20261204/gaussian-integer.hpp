// Compute floor((a*x+w)/p) for x,w<p. Write m=round(a*2^32/p) in two halves.
// Ignoring the low-by-low term costs <0.38; a half-unit bias gives a quotient
// equal to the desired floor or one below. The final integer comparison is exact.
template<uint32_t a> u32x8 gaussian_quotient(u32x8 x,u32x8 random,u32x8 w) {
    constexpr uint32_t p=998244353;
    constexpr uint32_t m=((uint64_t(a)<<32)+p/2)/p,lo=m&65535,hi=m>>16;
    static_assert(uint64_t(p)/2+uint64_t(65535)*lo+(1ull<<17)<(1ull<<31));
    static_assert(uint64_t((p-1)>>16)*lo+65535*hi+65535<INT32_MAX);
    auto upper=x>>16;
    auto num=ints(upper*lo+(x&65535)*hi+(random>>16))-32768;
    auto q=u32x8(num>>16)+upper*hi;
    auto r=x*a+w-q*p;
    return q-u32x8(r>=p);
}
template<bool grid> digits integer_gaussian(auto const& input,size_t i,u64x4& state) {
    constexpr uint32_t p=998244353;
    auto x=load(input,i);
    state^=state<<13;state^=state>>7;state^=state<<17;
    auto raw=u32x8(state);
    auto u=__builtin_shufflevector(raw,raw,0,2,4,6,1,3,5,7);
    u32x8 w;
    if constexpr(grid) {
        static_assert(p==119*(1u<<23)+1);
        w=(u>>9)*119+60;
    } else {
        auto pv=_mm256_set1_epi32(p);
        auto even=u64x4(_mm256_mul_epu32(__m256i(u),pv));
        auto odd=u64x4(_mm256_mul_epu32(__m256i(u64x4(u)>>32),pv));
        w=u32x8((even>>32)|(odd&0xffffffff00000000ULL));
    }
    auto q=gaussian_quotient<31348>(x,u,w),t=gaussian_quotient<3943>(x,u,w);
    return {ints(x-31348*q-3943*t),ints(31348*t-3943*q)};
}
