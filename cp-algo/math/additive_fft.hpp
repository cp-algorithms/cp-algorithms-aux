#ifndef CP_ALGO_MATH_ADDITIVE_FFT_HPP
#define CP_ALGO_MATH_ADDITIVE_FFT_HPP
#include "../number_theory/nimber.hpp"
#include "../util/big_alloc.hpp"
#include <immintrin.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <cstring>
#include <bit>
// Products in GF(2^64)[x] (GF(2^64) = GF(2)[t]/(t^64+t^4+t^3+t+1), as nimber::f2_64) through the
// additive FFT of Lin, Chung and Han (FOCS 2014) on a Cantor basis v_0 = 1, v_i^2 + v_i = v_{i-1}.
// With that basis the subspace polynomials s_i(x) = sum over bit-subsets j of i of x^{2^j} have
// binary coefficients and s_i(v_i) = 1, so converting to the "novel" basis X_k = prod s_i^{k_i}
// takes only xors, and the transform takes (N/2) log N products by constants.
namespace cp_algo::math::additive_fft {
    using u64 = uint64_t;
    using nimber::f2_64_product;
    inline constexpr int max_log = 22;  // operands up to 2^21 each

    // A solution of x^2 + x = c (the map is GF(2)-linear with kernel {0, 1}); c must have trace 0.
    inline u64 solve_artin_schreier(u64 c) {
        std::array<u64, 64> rows{};  // rows[r] bit j: bit r of (e_j^2 + e_j)
        for(int j = 0; j < 64; j++) {
            u64 e = u64(1) << j, col = f2_64_product(e, e) ^ e;
            for(int r = 0; r < 64; r++) {
                rows[r] |= ((col >> r) & 1) << j;
            }
        }
        std::array<int, 64> where, rhs;
        where.fill(-1);
        for(int r = 0; r < 64; r++) {
            rhs[r] = (c >> r) & 1;
        }
        int rank = 0;
        for(int j = 0; j < 64 && rank < 64; j++) {
            int piv = rank;
            while(piv < 64 && !((rows[piv] >> j) & 1)) {
                piv++;
            }
            if(piv == 64) {
                continue;
            }
            std::swap(rows[piv], rows[rank]);
            std::swap(rhs[piv], rhs[rank]);
            for(int r = 0; r < 64; r++) {
                if(r != rank && ((rows[r] >> j) & 1)) {
                    rows[r] ^= rows[rank];
                    rhs[r] ^= rhs[rank];
                }
            }
            where[j] = rank++;
        }
        u64 x = 0;
        for(int j = 0; j < 64; j++) {
            if(where[j] >= 0 && rhs[where[j]]) {
                x |= u64(1) << j;
            }
        }
        assert((f2_64_product(x, x) ^ x) == c);
        return x;
    }

    inline std::array<u64, max_log> const& cantor_basis() {
        static const auto v = [] {
            std::array<u64, max_log> v{};
            v[0] = 1;
            for(int i = 1; i < max_log; i++) {
                v[i] = solve_artin_schreier(v[i - 1]);
            }
            return v;
        }();
        return v;
    }

    using v4 = __m256i;
    // Reduce four 128-bit carryless products (low and high halves) modulo t^64 + t^4 + t^3 + t + 1.
    [[gnu::target("avx2"), gnu::always_inline]]
    inline v4 reduce4(v4 lo, v4 hi) {
        auto q = _mm256_srli_epi64(hi, 60);
        auto o = q ^ _mm256_srli_epi64(q, 1) ^ _mm256_srli_epi64(q, 3);
        return lo ^ hi ^ _mm256_slli_epi64(hi, 1) ^ _mm256_slli_epi64(hi, 3) ^ _mm256_slli_epi64(hi, 4)
             ^ o ^ _mm256_slli_epi64(o, 1) ^ _mm256_slli_epi64(o, 3) ^ _mm256_slli_epi64(o, 4);
    }
    [[gnu::target("avx2,vpclmulqdq"), gnu::always_inline]]
    inline v4 mul4(v4 x, v4 y) {
        auto p0 = _mm256_clmulepi64_epi128(x, y, 0x00), p1 = _mm256_clmulepi64_epi128(x, y, 0x11);
        return reduce4(_mm256_unpacklo_epi64(p0, p1), _mm256_unpackhi_epi64(p0, p1));
    }
    [[gnu::target("avx2,vpclmulqdq"), gnu::always_inline]]
    inline v4 mul4_const(v4 x, v4 c) {
        auto p0 = _mm256_clmulepi64_epi128(x, c, 0x00), p1 = _mm256_clmulepi64_epi128(x, c, 0x01);
        return reduce4(_mm256_unpacklo_epi64(p0, p1), _mm256_unpackhi_epi64(p0, p1));
    }
    [[gnu::target("avx2"), gnu::always_inline]]
    inline v4 load(u64 const* p) {return _mm256_loadu_si256((v4 const*)p);}
    [[gnu::target("avx2"), gnu::always_inline]]
    inline void store(u64* p, v4 x) {_mm256_storeu_si256((v4*)p, x);}

    // One level of the transform (inv = false) or its inverse, on words [lo_k, hi_k) of d.
    // The twiddle of block b is s_i(omega_{b 2^{i+1}}) = xor over bits t of b of v_{t+1}.
    template<bool inv>
    [[gnu::target("avx2,vpclmulqdq")]]
    void level(u64* d, int i, size_t lo_k, size_t hi_k) {
        auto const& v = cantor_basis();
        size_t h = size_t(1) << i;
        auto high = [&](size_t b) {
            u64 c = 0;
            for(int t = 8; b >> t; t++) {
                if((b >> t) & 1) {
                    c ^= v[t + 1];
                }
            }
            return c;
        };
        std::array<u64, 256> low;
        low[0] = 0;
        for(int t = 0; t < 8; t++) {
            for(int x = 0; x < (1 << t); x++) {
                low[x | 1 << t] = low[x] ^ v[t + 1];
            }
        }
        auto butterfly = [](v4 &lo, v4 &hi, v4 prod_hi_c) {
            lo ^= prod_hi_c;
            hi ^= lo;
        };
        size_t b0 = lo_k >> (i + 1), b1 = hi_k >> (i + 1);
        if(hi_k - lo_k < 8) {
            for(size_t b = b0; b < b1; b++) {
                u64 c = low[b & 255] ^ high(b & ~size_t(255));
                u64* p = d + b * 2 * h;
                for(size_t t = 0; t < h; t++) {
                    if constexpr(inv) {
                        p[h + t] ^= p[t];
                    }
                    p[t] ^= f2_64_product(c, p[h + t]);
                    if constexpr(!inv) {
                        p[h + t] ^= p[t];
                    }
                }
            }
        } else if(h >= 4) {
            for(size_t b = b0; b < b1; b++) {
                auto C = _mm256_set1_epi64x(low[b & 255] ^ high(b & ~size_t(255)));
                u64* p = d + b * 2 * h;
                for(size_t t = 0; t < h; t += 4) {
                    auto lo = load(p + t), hi = load(p + h + t);
                    if constexpr(inv) {
                        hi ^= lo;
                        lo ^= mul4_const(hi, C);
                    } else {
                        butterfly(lo, hi, mul4_const(hi, C));
                    }
                    store(p + t, lo);
                    store(p + h + t, hi);
                }
            }
        } else {
            // h = 1 or 2: regroup two vectors so the lanes pair up, with one twiddle per lane.
            for(size_t b = b0; b < b1; b += 4 / h) {
                u64 hb = high(b & ~size_t(255));
                u64* p = d + b * 2 * h;
                auto x = load(p), y = load(p + 4);
                v4 lo, hi, C;
                if(h == 2) {
                    lo = _mm256_permute2x128_si256(x, y, 0x20);
                    hi = _mm256_permute2x128_si256(x, y, 0x31);
                    u64 c0 = low[b & 255] ^ hb, c1 = low[(b + 1) & 255] ^ hb;
                    C = _mm256_setr_epi64x(c0, c0, c1, c1);
                } else {
                    lo = _mm256_unpacklo_epi64(x, y);
                    hi = _mm256_unpackhi_epi64(x, y);
                    C = _mm256_setr_epi64x(low[b & 255] ^ hb, low[(b + 2) & 255] ^ hb,
                                           low[(b + 1) & 255] ^ hb, low[(b + 3) & 255] ^ hb);
                }
                if constexpr(inv) {
                    hi ^= lo;
                    lo ^= mul4(hi, C);
                } else {
                    butterfly(lo, hi, mul4(hi, C));
                }
                if(h == 2) {
                    x = _mm256_permute2x128_si256(lo, hi, 0x20);
                    y = _mm256_permute2x128_si256(lo, hi, 0x31);
                } else {
                    x = _mm256_unpacklo_epi64(lo, hi);
                    y = _mm256_unpackhi_epi64(lo, hi);
                }
                store(p, x);
                store(p + 4, y);
            }
        }
    }

    // Evaluation at omega_k = sum of k_j v_j, k < 2^m, of the polynomial with novel-basis coefficients d.
    inline void transform(u64* d, int m) {
        for(int i = m - 1; i >= 0; i--) {
            level<false>(d, i, 0, size_t(1) << m);
        }
    }
    inline void inverse_transform(u64* d, int m) {
        for(int i = 0; i < m; i++) {
            level<true>(d, i, 0, size_t(1) << m);
        }
    }

    // Offsets of the lower terms of s_i, as distances below the leading coefficient.
    inline int lower_terms(int i, size_t (&off)[64]) {
        int cnt = 0;
        for(int j = 0; j < i; j++) {
            if((i & j) == j) {
                off[cnt++] = (size_t(1) << i) - (size_t(1) << j);
            }
        }
        return cnt;
    }
    // Monomial to novel basis: divide by s_{m-1}, then recurse on remainder and quotient. A term's
    // targets lie at least 2^{i-1} below it, so for i >= 3 four consecutive terms are done at once.
    [[gnu::target("avx2")]]
    inline void to_novel(u64* f, int m) {
        if(m == 0) {
            return;
        }
        int i = m - 1;
        size_t H = size_t(1) << i, off[64];
        int cnt = lower_terms(i, off);
        size_t k = 2 * H;
        if(i >= 3) {
            for(; k >= H + 4; k -= 4) {
                auto x = load(f + k - 4);
                for(int t = 0; t < cnt; t++) {
                    store(f + k - 4 - off[t], load(f + k - 4 - off[t]) ^ x);
                }
            }
        }
        while(k-- > H) {
            for(int t = 0; t < cnt; t++) {
                f[k - off[t]] ^= f[k];
            }
        }
        to_novel(f, m - 1);
        to_novel(f + H, m - 1);
    }
    [[gnu::target("avx2")]]
    inline void from_novel(u64* f, int m) {
        if(m == 0) {
            return;
        }
        int i = m - 1;
        size_t H = size_t(1) << i, off[64];
        from_novel(f, m - 1);
        from_novel(f + H, m - 1);
        int cnt = lower_terms(i, off);
        size_t k = H;
        if(i >= 3) {
            for(; k + 4 <= 2 * H; k += 4) {
                auto x = load(f + k);
                for(int t = 0; t < cnt; t++) {
                    store(f + k - off[t], load(f + k - off[t]) ^ x);
                }
            }
        }
        for(; k < 2 * H; k++) {
            for(int t = 0; t < cnt; t++) {
                f[k - off[t]] ^= f[k];
            }
        }
    }

    // Product of two polynomials over f2_64, each of length at most 2^21.
    [[gnu::target("avx2,vpclmulqdq")]]
    inline big_vector<nimber::f2_64> mul(auto const& a, auto const& b) {
        size_t n = std::size(a), k = std::size(b);
        if(!n || !k) {
            return {};
        }
        size_t need = n + k - 1;
        big_vector<nimber::f2_64> res(need);
        if(std::min(n, k) <= 16) {
            for(size_t i = 0; i < n; i++) {
                for(size_t j = 0; j < k; j++) {
                    res[i + j].r ^= f2_64_product(a[i].r, b[j].r);
                }
            }
            return res;
        }
        int m = std::bit_width(need - 1);
        big_vector<u64> A(size_t(1) << m), B(size_t(1) << m);
        for(size_t i = 0; i < n; i++) {
            A[i] = a[i].r;
        }
        for(size_t i = 0; i < k; i++) {
            B[i] = b[i].r;
        }
        to_novel(A.data(), m);
        to_novel(B.data(), m);
        transform(A.data(), m);
        transform(B.data(), m);
        for(size_t i = 0; i < A.size(); i += 4) {
            store(&A[i], mul4(load(&A[i]), load(&B[i])));
        }
        inverse_transform(A.data(), m);
        from_novel(A.data(), m);
        for(size_t i = 0; i < need; i++) {
            res[i].r = A[i];
        }
        return res;
    }
}
#endif // CP_ALGO_MATH_ADDITIVE_FFT_HPP
