#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <immintrin.h>
#include <utility>

template<class T,int n> using simd [[gnu::vector_size(sizeof(T)*n)]]=T;
using u32x8=simd<uint32_t,8>;
#include "gaussian-word-lift.hpp"

int main() {
    constexpr int64_t prime=998244353,root=911660635;
    int min_re=0,max_re=0,min_im=0,max_im=0;
    for(int64_t start=0;start<prime;start+=8) {
        u32x8 x{};
        for(int j=0;j<8;++j)x[j]=std::min(start+j,prime-1);
        auto [re,im]=gaussian_word_lift(x);
        for(int j=0;j<8;++j) {
            assert((re[j]+root*im[j]-x[j])%prime==0);
            assert(int16_t(re[j])==re[j] && int16_t(im[j])==im[j]);
            min_re=std::min(min_re,re[j]);max_re=std::max(max_re,re[j]);
            min_im=std::min(min_im,im[j]);max_im=std::max(max_im,im[j]);
        }
    }
    std::printf("%lld residues checked, real [%d,%d], imaginary [%d,%d]\n",
                static_cast<long long>(prime),min_re,max_re,min_im,max_im);
}
