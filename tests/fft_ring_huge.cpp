// Products whose transforms take 2^25 points and more, and ones that wrap an operand around
// the transform or have a short tail, all on the tiled kernel. Checked by evaluating both sides
// at random points modulo p.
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

int main() {
    std::mt19937_64 rng(20261209);
    constexpr size_t h = 1 << 24;
    // d = 1: two branches of 2^25 points.
    check<998244353>(2 * h, 2 * h - 5, false, rng);
    // d = 1: branches of 2^24 and 2^25 points with the longer operand wrapping around.
    check<998244353>(2 * h - h / 4, h / 4, false, rng);
    check<998244353>(3 * h, h / 2, false, rng);
    // d = 1: branches of 2^25 points with a short tail.
    check<998244353>(2 * h + 10, 2 * h + 10, false, rng);
    // d = 5 and d = 3: one transform of 2^25 points.
    check<1000000007>(h, h, false, rng);
    check<1000000007>(h, 0, true, rng);
    check<2147483647>(h + 3, h - 7, false, rng);
    // d = 5: 2^25 points with a short tail.
    check<1000000007>(h + 10, h + 10, false, rng);
    // d = 3 at operands of 2^26, just inside the rounding budget: 2^27 points.
    check<2147483647>(4 * h + 3, 4 * h - 7, false, rng);
}
