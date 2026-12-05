"""Use exact eight-lane quotients when filling the packed cubic plane."""
from prepare import here, store

source = (here / "billion-packed-cubic.cpp").read_text()
a = source.index("template<int operand> plane_digits plane_lift(")
b = source.index("plane_digits unpack_plane", a)
source = source[:a] + """using i32x8 = simd<int32_t, 8>;
template<int k> u32x8 plane_quotient(u32x8 x) {
    constexpr uint32_t a = std::abs(k);
    constexpr uint32_t m = ((uint64_t(a) << 32) + p/2) / p;
    // Replacing x by its upper word and the reciprocal by m costs < 1/2.
    static_assert(m <= 65535 && uint64_t(65535)*a*131072 + uint64_t((p-1)>>16)*p < uint64_t(p)*65536);
    auto upper = _mm256_mulhi_epu16(__m256i(x), _mm256_set1_epi16(m));
    auto q = u32x8(_mm256_srli_epi32(upper, 16));
    auto remainder = i32x8(x*a - q*p);
    q -= u32x8(remainder > int32_t(p/2));
    if constexpr (k < 0) return u32x8{} - q;
    return q;
}
""" + source[b:]
a = source.index("        auto one=[&](size_t j) {", source.index("auto real_fill="))
b = source.index("\n    };", a)
source = source[:a] + """        auto group = [&](size_t j) {
            u32x8 x;
            std::memcpy(&x, input.data()+j, sizeof(x));
            auto q = plane_quotient<int(quotients[operand][0])>(x);
            auto t = plane_quotient<int(quotients[operand][1])>(x);
            auto const& k = plane_kernel[operand];
            auto low = x - q*uint32_t(k[0]) - t*uint32_t(k[2]);
            auto high = u32x8{} - q*uint32_t(k[1]) - t*uint32_t(k[3]);
            auto packed = (low & ((1u<<plane_bits)-1)) | (high<<plane_bits);
            std::memcpy(answer.data()+operand*n+j, &packed, sizeof(packed));
            auto value = [&]<int half>() {
                auto part = [](u32x8 v) {
                    return i32x4(__builtin_shufflevector(v,v,4*half,4*half+1,4*half+2,4*half+3));
                };
                return plane_values<operand>({part(low),part(high)}).first * rw.at(j+4*half);
            };
            return std::array{value.template operator()<0>(),value.template operator()<1>()};
        };
        for (size_t i=0;i<h;i+=8) {
            auto lo=group(i), hi=group(h+i);
            out.at(i)={lo[0],hi[0]};
            out.at(i+4)={lo[1],hi[1]};
        }""" + source[b:]
store("billion-packed-word-quotients", source)
