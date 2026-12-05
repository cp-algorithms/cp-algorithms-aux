#undef main
#include <array>
#include <cassert>
#include <cstdio>
#include <random>
#include <vector>

int main() {
    using namespace word_lift;
    constexpr uint32_t p=998244353,root=911660635;
    using ring=quadratic<modint<p>>;
    ring::init();
    ring::lattice basis;
    std::mt19937 rng(666904);
    std::vector<uint32_t> input;
    for(int bits : {14,15}) {
        int step=1<<bits;
        for(int64_t c=0;c<=int64_t(p)+step;c+=step) {
            for(int j:{-step/2-1,-step/2,-step/2+1,-1,0,1,step/2-1,step/2,step/2+1}) {
                auto x=c+j;if(x>=0 && x<p)input.push_back(x);
            }
        }
    }
    input.push_back(p-1);
    for(size_t i=0;i<(1u<<20);++i)input.push_back(rng()%p);
    u64x4 state{123451,123452,123453,123454};
    size_t checks=0,fp_differences=0;
    auto check_class=[&](uint32_t x,int32_t re,int32_t im) {
        int64_t v=(re+int64_t(root)*im)%p;if(v<0)v+=p;
        assert(v==x);
    };
    for(size_t i=0;i<input.size();i+=8) {
        u64x4 published_state=state,control_state=state;
        auto exact=table_lift<14,true>(input,i,state);
        auto old=linear_lift_eight<p,false>(input,i,published_state,basis);
        auto lo=table_lift<14,false>(input,i,control_state),hi=table_lift<15,false>(input,i,control_state);
        for(size_t j=0;j<8 && i+j<input.size();++j) {
            uint32_t x=input[i+j],u=uint32_t(state[j%4]>>(j/4*32))^0x80000000u;
            uint64_t w=(uint64_t(u)*p)>>32;
            int64_t q=(int64_t(x)*31348+w)/p,t=(int64_t(x)*3943+w)/p;
            assert(exact.re[j]==int64_t(x)-q*31348-t*3943 && exact.im[j]==t*31348-q*3943);
            fp_differences+=exact.re[j]!=real(old[j/4])[j%4] || exact.im[j]!=imag(old[j/4])[j%4];
            for(auto z:{lo,hi}) {
                assert(z.re[j]>=INT16_MIN && z.re[j]<=INT16_MAX && z.im[j]>=INT16_MIN && z.im[j]<=INT16_MAX);
                check_class(x,z.re[j],z.im[j]);
            }
            ++checks;
        }
    }
    std::printf("%zu exact stochastic lifts and %zu deterministic range and congruence checks; %zu differences from the published floating lift\n",
                checks,2*checks,fp_differences);
}
