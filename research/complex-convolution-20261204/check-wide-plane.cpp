#undef main
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <random>

int main() {
    using namespace cubic_fft;
    using vector=std::array<int64_t,3>;
    static_assert(p==1000000007);
    constexpr vector e[2]{{-3,-5,0},{0,3,5}},u{260916,1033615,82161};
    constexpr vector v[2]{{-1033615,178755,260916},{82161,-260916,-951454}};
    constexpr int64_t R=377052388,S=924270649,C=int64_t(1)<<32;
    using complex=std::complex<long double>;
    long double r=-1.5L;
    for(int i=0;i<12;++i)r-=(r*r*r+r*r+1)/(3*r*r+2*r);
    auto re=(-1-r)/2;
    complex c(re,std::sqrt(-1/r-re*re));
    std::mt19937 random(123911);
    auto residue=[](__int128 x){return int64_t((x%p+p)%p);};
    long double worst=0;
    auto check=[&]<int operand>(u32x4 input) {
        auto [a,b]=evaluate_words<operand>(input);
        for(int j=0;j<4;++j) {
            int64_t x=input[j];
            // Widen the multiplication before taking a signed representative of its residue.
            auto low=[&](uint32_t t) {
                auto n=uint64_t(x)*t%uint64_t(C);
                return int64_t(n)-(n>=uint64_t(C/2)?C:0);
            };
            int64_t h=low(multipliers[operand][0]),k=low(multipliers[operand][1]);
            vector z;
            for(int t=0;t<3;++t) {
                auto n=x*e[operand][t]-h*u[t]-k*v[operand][t];
                assert(n%C==0);z[t]=n/C;
            }
            for(auto [t,s]:{std::pair{0,S},std::pair{1,R}}) {
                assert(residue(__int128(C)*(z[t]-s*z[2]))==residue(__int128(x)*(e[operand][t]-s*e[operand][2])));
            }
            auto real_value=static_cast<long double>(z[0])+r*(z[1]+r*z[2]);
            auto complex_value=static_cast<long double>(z[0])+c*(static_cast<long double>(z[1])+c*static_cast<long double>(z[2]));
            worst=std::max({worst,std::abs(real_value-a[j]),std::abs(complex_value.real()-real(b)[j]),
                            std::abs(complex_value.imag()-imag(b)[j])});
        }
    };
    for(unsigned i=0;i<(1u<<18);++i) {
        u32x4 x{};
        for(int j=0;j<4;++j)x[j]=uint32_t(random()%p);
        if(i<(1u<<16)) {
            x[0]=i;x[1]=p-1-i;x[2]=p/2+(int(i)-32768);x[3]=uint64_t(i)*(p-1)/65535;
        }
        check.template operator()<0>(x);check.template operator()<1>(x);
    }
    assert(worst<2e-8L);
    std::printf("%u cubic lifts, all finite coordinates exact, largest embedding discrepancy %.4Le\n",2u*(1u<<20),worst);
}
