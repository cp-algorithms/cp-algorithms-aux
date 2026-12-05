// U,V span the plane's kernel. Q*U+T*V=(P,0), with P odd.
// Choose signed low words r,t so that (x,0)-r*U-t*V is divisible by 2^16.
// Division produces a lift of x/2^16 in the finite field.
template<uint32_t P,int U0,int U1,int V0,int V1,int Q,int T,int Bits>
inline auto word_plane(u32x8 x) {
    using lanes=simd<int32_t,8>;
    static_assert(int64_t(Q)*U0+int64_t(T)*V0==P && int64_t(Q)*U1+int64_t(T)*V1==0);
    constexpr uint32_t inverse=[] {
        uint32_t v=1;
        for(int j=0;j<4;++j)v*=2-P*v;
        return v;
    }();
    static_assert((inverse*P&65535)==1);
    constexpr auto low=[](int a){return int(int16_t(uint16_t(a)));};
    constexpr int ul=low(U0),vl=low(V0);
    static_assert(int64_t(std::abs(ul)+std::abs(vl))*32768+65535<INT32_MAX);
    static_assert(int64_t(std::abs(U1)+std::abs(V1))*32768<INT32_MAX);
    static_assert(2ull*P+65536ull*(std::abs(U0)+std::abs(V0))<(uint64_t(1)<<Bits)*65536);
    static_assert(std::abs(U1)+std::abs(V1)<(1<<(32-Bits)));
    constexpr uint32_t multipliers=(uint32_t(Q)*inverse&65535)|(uint32_t(T)*inverse<<16);
    auto repeated=(x&65535)|(x<<16);
    auto digits=_mm256_mullo_epi16(__m256i(repeated),_mm256_set1_epi32(multipliers));
    auto dot=[&]<int u,int v>() {
        constexpr uint32_t factors=uint32_t(uint16_t(u))|(uint32_t(uint16_t(v))<<16);
        return lanes(_mm256_madd_epi16(digits,_mm256_set1_epi32(factors)));
    };
    auto l=lanes(x>>16)+((lanes(x&65535)-dot.template operator()<ul,vl>())>>16)
           -dot.template operator()<(U0-ul)/65536,(V0-vl)/65536>();
    auto h=(-dot.template operator()<U1,V1>())>>16;
    return std::pair{l,h};
}
