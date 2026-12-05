
inline auto gaussian_word_at(u32x8 x,u32x8 threshold) {
    using lanes=simd<int32_t,8>;
    constexpr int a=31348,b=3943,p=a*a+b*b;
    auto [re,im]=gaussian_word_lift(x);
    auto w=(u32x8(re)&65535)|(u32x8(im)<<16);
    auto dot=[&](int u,int v) {
        auto weights=uint32_t(uint16_t(u))|(uint32_t(uint16_t(v))<<16);
        return lanes(_mm256_madd_epi16(__m256i(w),_mm256_set1_epi32(weights)));
    };
    auto stochastic=[&](lanes numerator) {
        auto off=lanes(threshold);
        return lanes(numerator < -off)-lanes(numerator >= p-off);
    };
    auto q=stochastic(dot(a,b)),t=stochastic(dot(b,-a));
    return std::pair{re-a*q-b*t,im-b*q+a*t};
}

inline auto gaussian_word_center(u32x8 x,u64x4& state) {
    state^=state<<13;state^=state>>7;state^=state<<17;
    auto raw=u32x8(state);
    auto bits=__builtin_shufflevector(raw,raw,0,2,4,6,1,3,5,7);
    auto p=_mm256_set1_epi32(998244353);
    auto even=u64x4(_mm256_mul_epu32(__m256i(bits),p));
    auto odd=u64x4(_mm256_mul_epu32(__m256i(u64x4(bits)>>32),p));
    return gaussian_word_at(x,u32x8((even>>32)|(odd&0xffffffff00000000ULL)));
}
