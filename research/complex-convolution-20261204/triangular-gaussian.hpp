// In the Gaussian lattice, re + (b/a)*im = x - (p/a)*h. Choose this
// coordinate first, then choose im = a*q - b*h on its vertical line.
template<bool exact> auto triangular_gaussian(u32x8 x, u64x4& state) {
    constexpr uint32_t a=31348, b=3943, p=a*a+b*b;
    auto dot = [](u32x8 words, int lo, int hi) {
        auto weights = _mm256_set1_epi32(uint32_t(uint16_t(lo)) | (uint32_t(uint16_t(hi))<<16));
        return u32x8(_mm256_madd_epi16(__m256i(words), weights));
    };
    state ^= state<<13; state ^= state>>7; state ^= state<<17;
    auto raw = u32x8(state);
    auto noise = __builtin_shufflevector(raw,raw,0,2,4,6,1,3,5,7);
    auto g = noise>>16, v = noise&65535;
    auto upper = x>>15;
    auto parts = (upper<<16) | (x&32767);
    auto scaled = dot(parts,33,30427) + (g<<4) + 8;
    u32x8 h,q;
    if constexpr (exact) {
        // Both approximate slopes err by < 1/32. A downward bias makes
        // each guess exact or one too small; the true remainder decides.
        h = upper + u32x8(simd<int32_t,8>(scaled-32768)>>20);
        auto w = (p>>16)*g + (p>>17);
        h -= u32x8(x*a+w-h*p >= p);
        q = ((h*131892+(v<<4)+8+(1<<20)-32768)>>20)-1;
        auto t = (a*(2*v+1))>>17;
        q -= u32x8(h*b+t-q*a >= a);
    } else {
        h = upper + (scaled>>20);
        q = (h*131892+(v<<4)+8)>>20;
    }
    auto hq = h | (q<<16);
    using lanes = simd<int32_t,8>;
    return std::pair{lanes(x-dot(hq,a,b)),lanes(dot(hq,-int(b),a))};
}
