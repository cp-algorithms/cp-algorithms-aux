#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <immintrin.h>
#include <utility>

template<class T,int n> using simd [[gnu::vector_size(sizeof(T)*n)]]=T;
using u32x8=simd<uint32_t,8>;
using u64x4=simd<uint64_t,4>;
#ifdef CHECK_SINGLE_CARRY
#include "gaussian-single-carry.hpp"
#else
#include "gaussian-word-lift.hpp"
#include "gaussian-word-center.hpp"
#endif

int main() {
    constexpr uint32_t a=31348,b=3943,p=a*a+b*b;
    for(uint32_t start=0;start<p;start+=8) {
        u32x8 x{},qa{},qb{},ra{},rb{},ta{},tb{};
        for(int i=0;i<8;++i) {
            x[i]=std::min(start+i,p-1);
            uint64_t u=uint64_t(x[i])*a,v=uint64_t(x[i])*b;
            qa[i]=u/p;qb[i]=v/p;ra[i]=u%p;rb[i]=v%p;
            ta[i]=std::min(p-1,p-ra[i]);tb[i]=std::min(p-1,p-rb[i]);
        }
        for(auto w:std::array<u32x8,3>{u32x8{},ta,tb}) {
#ifdef CHECK_SINGLE_CARRY
            u32x8 draw;
            for(int i=0;i<8;++i)draw[i]=((uint64_t(w[i])<<32)+p-1)/p;
            auto [re,im]=gaussian_single_carry(x,draw);
#else
            auto [re,im]=gaussian_word_at(x,w);
#endif
            for(int i=0;i<8;++i) {
                int64_t u=qa[i]+(ra[i]+w[i]>=p),v=qb[i]+(rb[i]+w[i]>=p);
                assert(re[i]==int64_t(x[i])-a*u-b*v && im[i]==a*v-b*u);
                auto packed_re=re[i]+(im[i]>>3);
                assert(int16_t(packed_re)==packed_re && int16_t(im[i])==im[i]);
            }
        }
    }
    std::printf("%u residues, all conditional rounding intervals match exact division and the signed-word encoding\n",p);
}
