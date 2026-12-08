// Products whose result needs about 2^24 coefficients, for primes with d = 1, which take
// one tiled transform of 2^24 points instead of two branches of 2^23. Checked by evaluating
// both sides at random points modulo p.
#include "cp-algo/math/fft.hpp"
#include <cassert>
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
void check(size_t as, size_t bs, bool square, std::mt19937_64 &rng) {
    using T = modint<mod>;
    big_vector<T> a(as), b(square ? 0 : bs);
    for(auto &v: a) {
        v = rng() % mod;
    }
    for(auto &v: b) {
        v = rng() % mod;
    }
    auto c = a;
    if(square) {
        fft::mul(c, c);
    } else {
        fft::mul(c, b);
    }
    assert(c.size() == as + (square ? as : bs) - 1);
    for(int t = 0; t < 3; t++) {
        uint64_t x = rng() % mod;
        uint64_t fa = eval(a, x), fb = square ? fa : eval(b, x);
        assert(eval(c, x) == fa * fb % mod);
    }
}

template<int mod>
void run(std::mt19937_64 &rng) {
    constexpr size_t h = 1 << 23;
    check<mod>(h, h, false, rng);
    check<mod>(h + 16, h + 15, false, rng);  // short tail beyond 2^24
    check<mod>(h + 100, h - 200, false, rng);
    check<mod>(h - 3, h, false, rng);
    check<mod>(h, 0, true, rng);
}

int main() {
    std::mt19937_64 rng(20261208);
    run<998244353>(rng);
    run<2147483629>(rng);
}
