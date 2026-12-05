"""Compare signed coordinate projection with the Gaussian lattice projection."""
from prepare import here, store
from quarters import once

source = (here / "regular-short-words-8192.cpp").read_text()
marker = "// Both parsed word arrays are consumed."
source = once(source, marker, """// Nearest-even rounding is unchanged by subtracting an even multiple of p.
// Reduce the coordinates independently, then evaluate re + root * im modulo p.
u32x8 project_gaussian(vpoint lo, vpoint hi) {
    constexpr uint32_t p = 998244353, root = 911660635;
    constexpr uint32_t a = (1ull << 32) % p, b = uint64_t(a) * root % p;
    static_assert(uint64_t(root) * root % p == p - 1);
    static_assert((p + 65536ull) * (uint64_t(a) + b) < (uint64_t(p) << 31));
    auto remainder = [](vftype x) {
        auto q = round(x * (0.5 / p));
        auto r = _mm256_fnmadd_pd(__m256d(q), _mm256_set1_pd(2.0 * p), __m256d(x));
        return i32x4(_mm256_cvtpd_epi32(r));
    };
    auto pack = [&](vftype x, vftype y) {
        return u32x8(__builtin_shufflevector(remainder(x), remainder(y), 0,1,2,3,4,5,6,7));
    };
    auto r = pack(real(lo), real(hi)), i = pack(imag(lo), imag(hi));
    auto dot = [](u32x8 r, u32x8 i) {
        auto u = u64x4(_mm256_mul_epi32(__m256i(r), _mm256_set1_epi32(a)));
        auto v = u64x4(_mm256_mul_epi32(__m256i(i), _mm256_set1_epi32(b)));
        return montgomery_reduce(u + v + (uint64_t(p) << 31), p, arithmetic<p>::inv);
    };
    return reduce_once(u32x8(dot(r, i) | (dot(u32x8(u64x4(r) >> 32), u32x8(u64x4(i) >> 32)) << 32)), p);
}

""" + marker)
start = source.index("    auto project=[&](auto value,size_t j) {", source.index(marker))
end = source.index("    const vftype scale=", start)
source = source[:start] + """    auto project=[&](auto value,size_t j) {
        static_assert(p == 998244353);
        return project_gaussian(value(j), value(j+1));
    };
""" + source[end:]
store("regular-even-quotient", source)
