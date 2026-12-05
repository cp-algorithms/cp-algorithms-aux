#undef main
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <random>
#include <vector>

int main() {
    using namespace product_check;
    std::mt19937 rng(553103);
    int products=0,corruptions=0;
    for(size_t n:{1024u,8192u,524288u}) {
        std::vector<uint32_t> a(n),b(n),c(2*n);
        for(auto& x:a)x=rng()%prime;
        for(size_t shift:std::array<size_t,6>{0,63,64,n/2,n/2+1,n-1}) {
            b[shift]=1+rng()%(prime-1);
            for(size_t i=0;i<n;++i)c[i+shift]=(c[i+shift]+uint64_t(a[i])*b[shift])%prime;
        }
        c.back()=prime-1;
        assert(certified_halves(a,b,c) && c.back()==0);
        ++products;
        for(size_t i:std::array<size_t,9>{0,63,64,127,n-1,n,n+1,2*n-65,2*n-2}) {
            auto valid=c[i];
            c[i]=(valid+1)%prime;
            assert(!certified_halves(a,b,c));
            ++corruptions;
            c[i]=valid;
        }
    }
    std::printf("%d independent products verified, %d corruptions detected across both halves\n",products,corruptions);
}
