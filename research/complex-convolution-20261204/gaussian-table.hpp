constexpr uint32_t table_prime=998244353;
template<int bits> inline constexpr auto coarse_gaussian=[] {
    constexpr uint32_t step=1u<<bits;
    std::array<uint32_t,((table_prime-1+step/2)>>bits)+1> entries{};
    for(size_t i=0;i<entries.size();++i) {
        int64_t x=i*step;
        int64_t q=(x*31348+table_prime/2)/table_prime,t=(x*3943+table_prime/2)/table_prime;
        int64_t re=x-q*31348-t*3943,im=t*31348-q*3943;
        // For a 15-bit low digit, choose the neighboring Gaussian multiple
        // when the real part would leave the signed 16-bit interval.
        if constexpr(bits==15) {
            if(re>16384) {re-=31348;im-=3943;}
            if(re<-16384) {re+=31348;im+=3943;}
        }
        entries[i]=uint32_t(re+32768)|(uint32_t(uint16_t(im))<<16);
    }
    return entries;
}();

template<int bits,bool exact> digits table_lift(auto const& input,size_t i,u64x4& state) {
    constexpr uint32_t p=table_prime,step=1u<<bits;
    auto x=load(input,i),index=(x+step/2)>>bits;
    auto packed=u32x8(_mm256_i32gather_epi32(
        reinterpret_cast<const int*>(coarse_gaussian<bits>.data()),__m256i(index),4));
    // The biased low half remains in [0,65535], so this addition preserves im.
    packed=(packed+x-index*step)^32768u;
    ints re=ints(packed<<16)>>16,im=ints(packed)>>16;
    if constexpr(!exact)return {re,im};
    else {
        static_assert(bits<=14);
        state^=state<<13;state^=state>>7;state^=state<<17;
        auto lanes=u32x8(state);
        auto random=__builtin_shufflevector(lanes,lanes,0,2,4,6,1,3,5,7)^0x80000000u;
        auto pv=_mm256_set1_epi32(p);
        auto even=u64x4(_mm256_mul_epu32(__m256i(random),pv));
        auto odd=u64x4(_mm256_mul_epu32(__m256i(u64x4(random)>>32),pv));
        auto offset=ints(u32x8((even>>32)|(odd&0xffffffff00000000ULL)));
        constexpr uint32_t first=31348|(3943u<<16),second=3943|(uint32_t(uint16_t(-31348))<<16);
        auto adjust=[&](uint32_t pair) {
            auto d=ints(_mm256_madd_epi16(__m256i(packed),_mm256_set1_epi32(pair)))+offset;
            return u32x8(d<0)-u32x8(d>=int32_t(p));
        };
        // The basis is orthogonal with norm p. Its two dot products are
        // the residual numerators. Both adjustments are in {-1,0,1}.
        auto q=adjust(first),t=adjust(second);
        auto corrections=__m256i((q&65535u)|(t<<16));
        re-=ints(_mm256_madd_epi16(corrections,_mm256_set1_epi32(first)));
        im-=ints(_mm256_madd_epi16(corrections,_mm256_set1_epi32(second)));
        return {re,im};
    }
}
