#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <immintrin.h>
#include <random>
#include <utility>

template<class T, int n> using simd [[gnu::vector_size(sizeof(T)*n)]] = T;
using u32x8=simd<uint32_t,8>;
using u64x4=simd<uint64_t,4>;
#include "triangular-gaussian.hpp"

uint64_t previous(uint64_t v) {
    v^=v<<17; v^=v<<34;
    v^=v>>7; v^=v>>14; v^=v>>28; v^=v>>56;
    v^=v<<13; v^=v<<26; v^=v<<52;
    return v;
}

int main() {
    constexpr int64_t a=31348,b=3943,p=a*a+b*b,root=911660635;
    static_assert((a+b*root)%p==0 && (b-a*root)%p==0);
    std::mt19937 rng(443092);
    uint64_t count=0;
    int max_re[2]{},max_im[2]{};
    for (int i=0;i<(1<<16);++i) {
        u32x8 x{},noise{};
        for(int j=0;j<8;++j)
            x[j]=i<=(p>>15) ? std::clamp<int64_t>(int64_t(i)*32768+j-3,0,p-1) : rng()%p;
        for(int mode=0;mode<7;++mode) {
            u64x4 state{};
            for(int j=0;j<8;++j) {
                int64_t hmin=(p-(a*x[j])%p)%p;
                int64_t g=((hmin-(p>>17))+(p>>16)-1)/(p>>16);
                if(mode>=4) g=mode==4?0:mode==5?65535:rng()&65535;
                else g+=mode-1;
                g=std::clamp<int64_t>(g,0,65535);
                auto h=(a*x[j]+(p>>16)*g+(p>>17))/p;
                int64_t qmin=(a-(h*b)%a)%a;
                int64_t v=(qmin*131072+a-1)/(2*a);
                if(mode>=4)v=mode==4?0:mode==5?65535:rng()&65535;
                else v+=mode-1;
                noise[j]=uint32_t(g<<16)|std::clamp<int64_t>(v,0,65535);
            }
            for(int j=0;j<4;++j)state[j]=previous(noise[j]|(uint64_t(noise[j+4])<<32));
            auto other=state;
            auto exact=triangular_gaussian<true>(x,state),approx=triangular_gaussian<false>(x,other);
            for(int j=0;j<8;++j) {
                auto h=(a*x[j]+(p>>16)*(noise[j]>>16)+(p>>17))/p;
                auto q=(b*h+(a*(2*(noise[j]&65535)+1)>>17))/a;
                assert(exact.first[j]==int64_t(x[j])-a*h-b*q && exact.second[j]==a*q-b*h);
                for(auto k : {0,1}) {
                    auto& lifted=k?approx:exact;
                    int re=lifted.first[j],im=lifted.second[j],stored=re+(im>>3);
                    assert((re+root*im-x[j])%p==0);
                    assert(-32768<=stored && stored<=32767 && -32768<=im && im<=32767);
                    max_re[k]=std::max(max_re[k],std::abs(stored));
                    max_im[k]=std::max(max_im[k],std::abs(im));
                }
                ++count;
            }
        }
    }
    std::printf("%llu scalar quotient pairs and %llu modular lifts checked; maximum packed magnitudes (%d,%d) exact, (%d,%d) approximate\n",
                (unsigned long long)count,(unsigned long long)(2*count),max_re[0],max_im[0],max_re[1],max_im[1]);
}
