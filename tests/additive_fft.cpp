// Products over GF(2^64) through the additive FFT, against a schoolbook product for small and
// uneven sizes (including lengths just above powers of two) and against Karatsuba for larger ones.
#pragma GCC target("avx2,pclmul,vpclmulqdq")
#include "cp-algo/math/additive_fft.hpp"
#include "cp-algo/math/karatsuba.hpp"
#include <cassert>
#include <cstdint>
#include <random>
using namespace cp_algo;
using namespace cp_algo::math;
using nimber::f2_64;

big_vector<f2_64> random_poly(size_t n, std::mt19937_64 &rng) {
    big_vector<f2_64> a(n);
    for(auto &x: a) {
        x.r = rng();
    }
    return a;
}

int main() {
    std::mt19937_64 rng(20261221);
    for(size_t n: {1, 2, 3, 16, 17, 33, 64, 65, 100, 257, 1000}) {
        for(size_t k: {size_t(1), size_t(17), n, n + 1}) {
            auto a = random_poly(n, rng), b = random_poly(k, rng);
            big_vector<f2_64> c(n + k - 1);
            for(size_t i = 0; i < n; i++) {
                for(size_t j = 0; j < k; j++) {
                    c[i + j].r ^= nimber::f2_64_product(a[i].r, b[j].r);
                }
            }
            auto d = additive_fft::mul(a, b);
            assert(d.size() == c.size());
            for(size_t i = 0; i < c.size(); i++) {
                assert(d[i].r == c[i].r);
            }
        }
    }
    // All coefficients 2^63 (the top bit, which exercises the reduction) and the largest judge size.
    for(size_t n: {size_t(1) << 12, size_t(1) << 19}) {
        auto a = random_poly(n, rng), b = random_poly(n, rng);
        if(n == size_t(1) << 12) {
            for(auto &x: a) {
                x.r = uint64_t(1) << 63;
            }
        }
        auto c = karatsuba(a, b), d = additive_fft::mul(a, b);
        assert(c.size() == d.size());
        for(size_t i = 0; i < c.size(); i++) {
            assert(c[i].r == d[i].r);
        }
    }
}
