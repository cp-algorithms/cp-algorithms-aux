#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <utility>

template<class T,int n> using simd [[gnu::vector_size(n*sizeof(T))]]=T;
using u32x8=simd<uint32_t,8>;
#include "word-plane.hpp"

template<uint32_t p,int ul,int uh,int vl,int vh,int q,int t,int bits>
void check() {
    constexpr int64_t det=int64_t(ul)*vh-int64_t(vl)*uh;
    static_assert(det==p || det==-int64_t(p));
    uint32_t inverse=1;
    while((uint32_t(det)*inverse&65535)!=1)inverse+=2;
    int max_l=0,max_h=0;
    for(uint32_t i=0;i<p;i+=8) {
        u32x8 words{i,i+1,i+2,i+3,i+4,i+5,i+6,i+7};
        auto [l,h]=word_plane<p,ul,uh,vl,vh,q,t,bits>(words);
        for(int j=0;j<8 && i+j<p;++j) {
            auto x=words[j];
            int64_t r=int16_t(uint16_t(x*uint32_t(vh)*inverse));
            int64_t s=int16_t(uint16_t(x*uint32_t(-uh)*inverse));
            assert(65536ll*l[j]+r*ul+s*vl==x && 65536ll*h[j]+r*uh+s*vh==0);
            uint32_t packed=(uint32_t(l[j])&((1u<<bits)-1))|(uint32_t(h[j])<<bits);
            assert((int32_t(packed<<(32-bits))>>(32-bits))==l[j] && (int32_t(packed)>>bits)==h[j]);
            max_l=std::max(max_l,std::abs(l[j]));max_h=std::max(max_h,std::abs(h[j]));
        }
    }
    std::printf("%u residues, max |l| %d, max |h| %d\n",p,max_l,max_h);
}
int main() {
    check<1000000007,-179336,1611,51221,5116,-5116,1611,18>();
    check<1000000007,-20403,5116,-201890,1611,1611,-5116,18>();
    check<998244353,-32525,-15561,-48748,7369,-7369,-15561,17>();
    check<998244353,48748,7369,32525,-15561,15561,7369,17>();
}
