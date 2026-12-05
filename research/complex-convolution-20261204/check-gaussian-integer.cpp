#undef main
#include <array>
#include <cassert>
#include <cstdio>
#include <random>

int main() {
    using namespace word_lift;
    constexpr uint32_t p=998244353;
    std::mt19937 rng(940037);
    uint64_t checks=0;
    auto check=[&]<uint32_t a>(u32x8 x) {
        u32x8 random{},threshold{};
        for(size_t j=0;j<8;++j) {
            random[j]=rng();
            uint32_t edge=(p-(uint64_t(x[j])*a%p))%p;
            threshold[j]=((uint64_t(edge)<<32)+p-1)/p;
        }
        for(u32x8 u:{u32x8{},u32x8{}+UINT32_MAX,random,threshold-1,threshold,threshold+1}) {
            u32x8 exact{},grid=(u>>9)*119+60;
            for(size_t j=0;j<8;++j)exact[j]=(uint64_t(u[j])*p)>>32;
            for(u32x8 w:{exact,grid}) {
                auto q=gaussian_quotient<a>(x,u,w);
                for(size_t j=0;j<8;++j) {
                    assert(q[j]==(uint64_t(x[j])*a+w[j])/p);
                    ++checks;
                }
            }
        }
    };
    for(size_t i=0;i<(1u<<17);++i) {
        u32x8 x;
        for(size_t j=0;j<8;++j) {
            uint32_t word=rng()%p;
            if(i<(p>>16)+1)word=std::min<uint64_t>(p-1,std::max<int64_t>(0,int64_t(i)*65536+int(j)-3));
            x[j]=word;
        }
        check.template operator()<31348>(x);
        check.template operator()<3943>(x);
    }
    std::printf("%llu stochastic Gaussian quotients matched scalar 64-bit division\n",
                static_cast<unsigned long long>(checks));
}
