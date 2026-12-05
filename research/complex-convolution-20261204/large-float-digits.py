"""Save exactly representable Gaussian coordinates across the two full-size FFTs."""
from prepare import here, store
from quarters import once


def candidate(operands):
    source = (here / "large-unwrapped-release-input.cpp").read_text()
    i = source.index("        template<bool stream, bool unit>\n        static void fill(")
    j = source.index("        // Lift a range", i)
    fill = source[i:j]
    fill = once(fill, "template<bool stream, bool unit>", "template<bool stream, bool unit, int digits = 0>")
    fill = once(fill, "bool transform = true)", """bool transform = true,
                         uint32_t* real_words = nullptr, float* imaginary = nullptr)""")
    fill = once(fill, "                auto v = __builtin_convertvector(bits, vftype);", """                if constexpr(digits == 2) {
                    static_assert(stream && unit);
                    __m128 im;
                    std::memcpy(&im, imaginary + i, sizeof(im));
                    _mm256_stream_pd(dst + 2 * i, _mm256_cvtps_pd(std::bit_cast<__m128>(bits)));
                    _mm256_stream_pd(dst + 2 * i + flen, -_mm256_cvtps_pd(im));
                    return;
                }
                auto v = __builtin_convertvector(bits, vftype);""")
    fill = once(fill, "                if constexpr(!unit) {im = im * L.scale;}", """                if constexpr(digits == 1) {
                    static_assert(stream && unit);
                    // The reduced Gaussian lattice gives integer coordinates below 2^24.
                    __m128 x = _mm256_cvtpd_ps(__m256d(re)), y = _mm256_cvtpd_ps(__m256d(im));
                    std::memcpy(real_words + i, &x, sizeof(x));
                    std::memcpy(imaginary + i, &y, sizeof(y));
                }
                if constexpr(!unit) {im = im * L.scale;}""")
    source = source[:i] + fill + source[j:]
    source = once(source, "        static void mul_branches(auto& a, auto const& b, bool square) {",
                  "        template<int saved = 0> static void mul_branches(auto& a, auto& b, bool square) {")
    source = once(source, "            for(bool negative: {false, true}) {", """            std::unique_ptr<float[]> imag_a, imag_b;
            if constexpr(saved >= 1) imag_a = std::make_unique_for_overwrite<float[]>(as);
            if constexpr(saved == 2) imag_b = std::make_unique_for_overwrite<float[]>(bs);
            for(bool negative: {false, true}) {""")
    source = once(source, "                    if constexpr(cvector::fuse_forward) {", """                    if constexpr(saved != 0) {
                        assert(!square && as == n && bs == n && n == (1 << 24));
                        auto run = [&]<bool neg>() {
                            constexpr int mode = neg ? 2 : 1;
                            fill<true, true, mode>(A, a_lower, a_upper, n, neg, seed_a, false, out, imag_a.get());
                            if constexpr(saved == 2)
                                fill<true, true, mode>(B, b_lower, b_upper, n, neg, seed_b, false, b.data(), imag_b.get());
                            else fill<true, true>(B, b_lower, b_upper, n, neg, seed_b);
                            A.template cache_product<neg>(B);
                        };
                        if(negative) run.template operator()<true>();
                        else run.template operator()<false>();
                    } else if constexpr(cvector::fuse_forward) {""")
    old = "            else gaussian_ring::mul_branches(a,b,false);"
    return once(source, old, f"            else if(n == (1u << 24) && m == n) gaussian_ring::mul_branches<{operands}>(a,b,false);\n" + old)


if __name__ == "__main__":
    for count in (1, 2):
        store("large-float-digits-" + str(count), candidate(count))
