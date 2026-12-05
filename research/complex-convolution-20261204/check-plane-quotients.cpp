#undef main
#include <cstdio>

int main() {
    using namespace cubic_fft;
    for(uint32_t i=0;i<p;i+=8) {
        u32x8 x{i,i+1,i+2,i+3,i+4,i+5,i+6,i+7};
        auto a=plane_quotient<-5116>(x),b=plane_quotient<1611>(x);
        for(uint32_t j=0;j<8 && i+j<p;++j) {
            auto q=(uint64_t(x[j])*5116+p/2)/p,t=(uint64_t(x[j])*1611+p/2)/p;
            if(a[j]!=uint32_t(0-q) || b[j]!=t)return 1;
        }
    }
    std::printf("%llu signed rounded plane quotients matched integer division\n",2ull*p);
}
