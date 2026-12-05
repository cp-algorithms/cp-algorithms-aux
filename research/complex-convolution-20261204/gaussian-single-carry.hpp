// p-1=119*2^23. Include the common random offset in the fixed-point
// quotient estimate. An unsigned remainder needs at most one carry.
inline auto gaussian_single_carry(u32x8 x,u32x8 draw) {
    using lanes=simd<int32_t,8>;
    constexpr uint32_t a=31348,b=3943,p=a*a+b*b;
    auto wide=_mm256_set1_epi32(p);
    auto even=u64x4(_mm256_mul_epu32(__m256i(draw),wide));
    auto odd=u64x4(_mm256_mul_epu32(__m256i(u64x4(draw)>>32),wide));
    auto w=u32x8((even>>32)|(odd&0xffffffff00000000ULL));
    auto high=x>>15;
    auto digits=__m256i((high<<16)|(x&32767));
    auto fixed=[&](int lo,int hi) {
        return lanes(_mm256_madd_epi16(digits,_mm256_set1_epi32(lo|(hi<<16))));
    };
    auto off=lanes(draw>>12)-32768;
    auto q=high+u32x8((fixed(33,30427)+off)>>20);
    auto t=(high>>3)+u32x8((fixed(4,4647)+lanes((high&7)<<17)+off)>>20);
    q-=u32x8(x*a+w-q*p>=p);
    t-=u32x8(x*b+w-t*p>=p);
    auto qt=__m256i(q|(t<<16));
    auto re=lanes(x)-lanes(_mm256_madd_epi16(qt,_mm256_set1_epi32(a|(b<<16))));
    auto im=lanes(_mm256_madd_epi16(qt,_mm256_set1_epi32(uint16_t(-int(b))|(a<<16))));
    return std::pair{re,im};
}

inline auto gaussian_carry_lift(u32x8 x,u64x4& state) {
    state^=state<<13;state^=state>>7;state^=state<<17;
    auto noise=u32x8(state);
    return gaussian_single_carry(x,__builtin_shufflevector(noise,noise,0,2,4,6,1,3,5,7));
}
