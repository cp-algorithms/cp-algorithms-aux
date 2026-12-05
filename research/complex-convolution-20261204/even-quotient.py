"""Recover both cubic projections from three signed remainders after one rounding."""
from prepare import here, store
from quarters import once

source = (here / "billion-low-words.cpp").read_text()
marker = "template<size_t j> u32x8 project_three("
source = once(source, marker, """// Subtracting an even integer preserves ties-to-even. Even when x has
// a fractional part, the nearest signed remainder needs just one conversion.
u32x4 signed_remainder(vftype x) {
    auto q = round(x * (0.5 / p));
    auto r = _mm256_fnmadd_pd(__m256d(q), _mm256_set1_pd(2.0 * p), __m256d(x));
    return u32x4(_mm256_cvtpd_epi32(r));
}
""" + marker)
start = source.index(marker)
end = source.index("constexpr double sr=", start)
projection = source[start:end]
projection = once(projection, "u64x4 even{},odd{};", "u64x4 even = u64x4{} + (uint64_t(p) << 31), odd = even;")
projection = projection.replace("_mm256_mul_epu32", "_mm256_mul_epi32")
projection = once(projection, """    // 3*p^2 < p*2^32. One REDC and one conditional subtraction suffice.
    static_assert(3ULL*p<(1ULL<<32));""", """    // For |r| <= p + 65536 the bias keeps either dot product in [0, 2^32 p).
    // It is a multiple of p, so the Montgomery reduction still gives the same residue.
    constexpr uint64_t sum = [] {
        uint64_t s = 0;
        for (auto c : projection[j]) s += uint64_t(c) * F::r32 % p;
        return s;
    }();
    static_assert((p + 65536ull) * sum < (uint64_t(p) << 31));""")
source = source[:start] + projection + source[end:]
source = once(source, "return std::array{centered::residue(raw[0]),centered::residue(raw[1]),centered::residue(raw[2])};",
              "return std::array{signed_remainder(raw[0]),signed_remainder(raw[1]),signed_remainder(raw[2])};")
store("billion-even-quotient", source)
