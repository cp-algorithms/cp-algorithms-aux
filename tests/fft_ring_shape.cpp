// The rounding budget of the ring product follows the shape of the reduced lattice basis:
// its two squared lengths are a*p and c*p with a*c - b^2 = d, and the rounding error grows
// with a + c. Primes with the same d can have different shapes, so the longest accepted
// product differs between them. Products are checked against the closed form for equal
// coefficients and by evaluating both sides at random points modulo p.
#include "cp-algo/math/fft.hpp"
#include "cp-algo/number_theory/modint.hpp"
#include "cp-algo/util/big_alloc.hpp"
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <random>
using namespace cp_algo;
using namespace cp_algo::math;

template<int mod>
uint64_t eval(big_vector<modint<mod>> const& a, uint64_t x) {
    uint64_t r = 0;
    for(size_t i = a.size(); i-- > 0;) {
        r = (r * x + a[i].getr()) % mod;
    }
    return r;
}

template<int mod>
void check_shape(uint32_t d, uint32_t shape, size_t accepted, size_t rejected) {
    using ring = fft::quadratic<modint<mod>>;
    assert(ring::usable(accepted, accepted));
    assert(ring::d == d && ring::shape == shape);
    assert(!rejected || !ring::usable(rejected, rejected));
    // Both lattice coordinates share one rounding noise, so the basis must not be acute.
    int64_t dot = int64_t(ring::a) * ring::a2 + int64_t(d) * ring::b * ring::b2;
    assert(dot <= 0 && dot % mod == 0);
}

template<int mod>
void check_product(size_t n, std::mt19937_64 &rng) {
    using T = modint<mod>;
    // Random operands, compared at random points.
    big_vector<T> a(n), b(n);
    for(auto &v: a) {
        v = rng() % mod;
    }
    for(auto &v: b) {
        v = rng() % mod;
    }
    auto c = a;
    fft::mul(c, b);
    assert(c.size() == 2 * n - 1);
    for(int t = 0; t < 3; t++) {
        uint64_t x = rng() % mod;
        assert(eval(c, x) == eval(a, x) * eval(b, x) % mod);
    }
    // Equal coefficients: coefficient k of the product is v^2 * min(k + 1, 2n - 1 - k).
    uint64_t v = mod - 2, vv = v * v % mod;
    big_vector<T> e(n, T(v));
    auto f = e;
    fft::mul(f, e);
    assert(f.size() == 2 * n - 1);
    for(size_t k = 0; k < 2 * n - 1; k++) {
        assert(f[k].getr() == vv * (std::min(k + 1, 2 * n - 1 - k) % mod) % mod);
    }
}

int main() {
    constexpr size_t m = size_t(1) << 20;
    // d = 19: the shape (4, 5) takes operands of 2^24, the shape (1, 19) only of 2^22.
    check_shape<2147483399>(19, 9, 16 * m, 0);
    check_shape<2147470751>(19, 20, 4 * m, 8 * m);
    // d = 67: (4, 17) takes 2^22, (1, 67) only 2^19.
    check_shape<2147260631>(67, 21, 4 * m, 8 * m);
    check_shape<2143023671>(67, 68, m / 2, m);
    // Common moduli keep their lengths.
    check_shape<998244353>(1, 2, 64 * m, 0);
    check_shape<1000000007>(5, 5, 64 * m, 0);
    check_shape<2147483647>(3, 4, 64 * m, 0);
    // Products at the longest accepted power of two, for a balanced and a long thin shape.
    std::mt19937_64 rng(20261211);
    check_product<2147260631>(4 * m, rng);
    check_product<2143023671>(m / 2, rng);
}
