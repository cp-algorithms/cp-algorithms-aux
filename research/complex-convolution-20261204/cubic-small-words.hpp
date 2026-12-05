using signed_words=simd<int32_t,8>;
template<int k> signed_words centered_multiple(u32x8 x) {
    constexpr uint32_t a=k<0 ? -k : k;
    constexpr uint64_t m=((uint64_t(a)<<32)+p/2)/p;
    static_assert(m<=65535 && uint64_t(p)/2+65535*m < (1ull<<31));
    // x*k/p and (x>>16)*m/65536 differ by less than one half. Taking the
    // floor of the latter leaves the true remainder between -p/2 and 3p/2.
    auto halves=_mm256_mulhi_epu16(__m256i(x),_mm256_set1_epi16(m));
    auto q=u32x8(_mm256_srli_epi32(halves,16));
    auto z=signed_words(x*a-q*p);
    z-=signed_words(z>int32_t(p/2))&int32_t(p);
    if constexpr(k<0)return -z;
    return z;
}
template<int operand> auto word_digits(u32x8 x) {
    constexpr int a=int(quotients[operand][0]),b=int(quotients[operand][1]);
    return std::array{centered_multiple<a>(x),centered_multiple<b>(x)};
}
template<int operand,int half> auto word_embeddings(std::array<signed_words,2> const& z) {
    auto convert=[](signed_words x) {
        if constexpr(half)return __builtin_convertvector(__builtin_shufflevector(x,x,4,5,6,7),vftype);
        else return __builtin_convertvector(__builtin_shufflevector(x,x,0,1,2,3),vftype);
    };
    auto a=convert(z[0]),b=convert(z[1]);
    auto lane=[&](int i){return a*embed[operand][0][i]+b*embed[operand][1][i];};
    return std::pair{lane(0),vpoint{lane(1),lane(2)}};
}
