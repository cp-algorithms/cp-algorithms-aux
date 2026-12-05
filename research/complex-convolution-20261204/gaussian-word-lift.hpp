// A Gaussian lift for p = 15232*65536+1 = a^2+b^2. Write M*x-p*q
// as M*(x-15232*q)-q. Its two signed low words remove multiples of
// (a,b) and (b,-a); division by M leaves a representative of x itself.
inline auto gaussian_word_lift(u32x8 x) {
    using lanes=simd<int32_t,8>;
    constexpr int a=31348,b=3943,M=65536,L=15232;
    static_assert(a*a+b*b==L*M+1);
    auto f=_mm256_cvtepi32_ps(__m256i(x));
    auto q=lanes(_mm256_cvtps_epi32(_mm256_mul_ps(f,_mm256_set1_ps(1.f/L))));
    auto low=u32x8(-q);
    auto repeated=(low&65535)|(low<<16);
    auto digits=_mm256_mullo_epi16(__m256i(repeated),_mm256_set1_epi32(a|(b<<16)));
    auto dot=[&](int u,int v) {
        auto weights=uint32_t(uint16_t(u))|(uint32_t(uint16_t(v))<<16);
        return lanes(_mm256_madd_epi16(digits,_mm256_set1_epi32(weights)));
    };
    auto re=lanes(x)-L*q+((-q-dot(a,b))>>16);
    auto im=dot(-b,a)>>16;
    return std::pair{re,im};
}
