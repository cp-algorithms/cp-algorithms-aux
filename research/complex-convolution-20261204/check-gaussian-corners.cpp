#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <immintrin.h>
#include <utility>

template<class T,int size> using simd [[gnu::vector_size(sizeof(T)*size)]]=T;
using u32x8=simd<uint32_t,8>;
#include "gaussian-corners.hpp"

int main() {
    constexpr uint32_t a=31348,b=3943,p=a*a+b*b,root=911660635;
    static_assert((a+b*uint64_t(root))%p==0 && (uint64_t(a)*root)%p==b);
    int low_re=0,high_re=0,low_im=0,high_im=0;
    uint64_t flipped=0;
    for(uint32_t start=0;start<p;start+=8) {
        u32x8 x{},q{},t{},fq{},ft{},near{};
        for(int j=0;j<8;++j) {
            x[j]=std::min(p-1,start+j);
            uint64_t ax=uint64_t(a)*x[j],bx=uint64_t(b)*x[j];
            q[j]=ax/p;t[j]=bx/p;fq[j]=ax%p;ft[j]=bx%p;
            uint32_t r=x[j]-a*q[j]-b*t[j];
            near[j]=r<a+b-32767 || r>32767;
            if(start+j<p)flipped+=near[j];
        }
        // These are the three possible starts of constant intervals in [0,p).
        // If the second jump would be at p, the last interval is already covered.
        u32x8 second{};
        for(int j=0;j<8;++j)second[j]=near[j]?std::min(p-1,p-ft[j]):ft[j];
        for(auto w:std::array<u32x8,3>{u32x8{},fq,second}) {
            auto [re,im]=gaussian_corners(x,w);
            for(int j=0;j<8;++j) {
                uint32_t u=q[j]+(fq[j]>w[j]),v=t[j]+(ft[j]>(near[j]?p-1-w[j]:w[j]));
                assert(re[j]==int64_t(x[j])-int64_t(a)*u-int64_t(b)*v);
                assert(im[j]==int64_t(a)*v-int64_t(b)*u);
                assert(-32767<=re[j] && re[j]<=32767 && -32767<=im[j] && im[j]<=32767);
                low_re=std::min(low_re,re[j]);high_re=std::max(high_re,re[j]);
                low_im=std::min(low_im,im[j]);high_im=std::max(high_im,im[j]);
            }
        }
    }
    std::printf("%u residues, every threshold interval, %llu reversed, re [%d,%d], im [%d,%d]\n",
                p,static_cast<unsigned long long>(flipped),low_re,high_re,low_im,high_im);
}
