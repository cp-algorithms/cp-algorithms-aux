namespace word_lift {
using namespace shallow;
using ints=simd<int32_t,8>;
using floats=simd<float,8>;
struct digits {ints re,im;};

template<uint32_t p,bool exact> digits read(auto const& input,size_t i,u64x4& state) {
    constexpr int a=p==998244353?31348:-14333, b=p==998244353?3943:-18945;
    constexpr int c=p==998244353?3943:54529, d=p==998244353?-31348:2306;
    constexpr int numerator_q=p==998244353?31348:2306,numerator_t=p==998244353?3943:18945;
    auto x=load(input,i);
    auto xf=__builtin_convertvector(ints(x),floats);
    state^=state<<13;state^=state>>7;state^=state<<17;
    auto bits=u32x8(state);
    auto words=__builtin_shufflevector(bits,bits,0,2,4,6,1,3,5,7);
    floats noise;
    u32x8 w;
    if constexpr(exact) {
        // w=floor(U*p/2^32) using the same U for both quotients.
        auto pv=_mm256_set1_epi32(p);
        auto even=u64x4(_mm256_mul_epu32(__m256i(words),pv));
        auto odd=u64x4(_mm256_mul_epu32(__m256i(u64x4(words)>>32),pv));
        w=u32x8((even>>32)|(odd&0xffffffff00000000ULL));
        noise=__builtin_convertvector(ints(w),floats)*(1.f/p)-0x1p-6f;
    } else {
        noise=__builtin_convertvector(ints(words),floats)*0x1p-32f;
    }
    auto quotient=[&]<uint32_t m>() {
        auto estimate=xf*(float(m)/p)+noise;
        if constexpr(exact) {
            // The total binary32 error before subtracting 1/64 is <1/128.
            // q never exceeds floor((x*m+w)/p) and is at most one below it.
            auto q=u32x8(__builtin_convertvector(estimate,ints));
            auto remainder=x*m+w-q*p;
            return q-u32x8(remainder>=p);
        } else return u32x8(_mm256_cvtps_epi32(__m256(estimate)));
    };
    auto q=quotient.template operator()<numerator_q>(),t=quotient.template operator()<numerator_t>();
    return {ints(x-q*uint32_t(a)-t*uint32_t(c)),ints(u32x8{}-q*uint32_t(b)-t*uint32_t(d))};
}
template<int half> vftype convert(ints x) {
    if constexpr(half) return __builtin_convertvector(__builtin_shufflevector(x,x,4,5,6,7),vftype);
    else return __builtin_convertvector(__builtin_shufflevector(x,x,0,1,2,3),vftype);
}
}
