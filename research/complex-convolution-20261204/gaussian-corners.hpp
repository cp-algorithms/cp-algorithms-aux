// p=a^2+b^2. Choose the correlation of the two stochastic roundings
// from the input alone so that both output coordinates fit signed 16 bits.
inline auto gaussian_corners(u32x8 x,u32x8 threshold) {
    constexpr uint32_t a=31348,b=3943,p=a*a+b*b,limit=32767;
    using signed_words=simd<int32_t,8>;
    auto high=x>>15;
    auto halves=__m256i((high<<16)|(x&32767));
    auto dot=[&](int lo,int hi) {
        return signed_words(_mm256_madd_epi16(halves,_mm256_set1_epi32(lo|(hi<<16))));
    };
    // The rounded slopes times the two 15-bit limbs miss the scaled
    // numerator by less than 32768. Each lower estimate needs at most one carry.
    auto q=high+u32x8((dot(33,30427)-32768)>>20);
    auto t=(high>>3)+u32x8((dot(4,4647)+signed_words((high&7)<<17)-32768)>>20);
    auto fq=x*a-q*p,ft=x*b-t*p;
    auto cq=u32x8(fq>=p),ct=u32x8(ft>=p);
    q-=cq;t-=ct;fq-=cq&p;ft-=ct&p;
    auto r=x-a*q-b*t;
    auto near=u32x8(r<a+b-limit)|u32x8(r>limit);
    auto other=threshold^((threshold^(p-1-threshold))&near);
    q-=u32x8(fq>threshold);
    t-=u32x8(ft>other);
    return std::pair{signed_words(x-a*q-b*t),signed_words(a*t-b*q)};
}
