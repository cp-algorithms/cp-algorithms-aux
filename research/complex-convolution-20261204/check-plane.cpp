#undef main
#include <array>
#include <cassert>
#include <cstdio>
#include <random>
#include <vector>

int main() {
    using namespace cubic_fft;
    std::mt19937 rng(220643);
    size_t checked=0;
    auto one=[&]<int operand>() {
        constexpr int a=int(quotients[operand][0]),b=int(quotients[operand][1]);
        std::vector<uint32_t> inputs{0,1,p/2,p-2,p-1};
        for(int k:{std::abs(a),std::abs(b)}) for(int q=0;q<k;++q) {
            int64_t edge=(2ll*q+1)*p/(2*k);
            for(int d=-2;d<=2;++d) if(edge+d>=0 && edge+d<p)inputs.push_back(edge+d);
        }
        for(size_t i=0;i<1u<<20;++i)inputs.push_back(rng()%p);
        while(inputs.size()%4)inputs.push_back(p-1);
        for(size_t i=0;i<inputs.size();i+=4) {
            u32x4 x;std::memcpy(&x,inputs.data()+i,sizeof(x));
            auto digits=plane_lift<operand>(x),z=unpack_plane(pack_plane(digits));
            for(size_t j=0;j<4;++j) {
                auto nearest=[&](int k) {auto q=(int64_t(x[j])*std::abs(k)+p/2)/p;return k<0 ? -q : q;};
                auto Q=nearest(a),T=nearest(b);
                auto const& u=plane_kernel[operand];
                int64_t l=int64_t(x[j])-Q*u[0]-T*u[2],h=-Q*u[1]-T*u[3];
                assert(l==digits.l[j] && l==z.l[j] && h==digits.h[j] && h==z.h[j]);
                assert(l>=-(1ll<<(plane_bits-1)) && l<(1ll<<(plane_bits-1)));
                assert(h>=-(1ll<<(31-plane_bits)) && h<(1ll<<(31-plane_bits)));
                ++checked;
            }
        }
    };
    one.template operator()<0>();one.template operator()<1>();
    std::printf("p=%u: %zu pairs matched signed integer division and round-tripped through 32 bits\n",p,checked);
}
