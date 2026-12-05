#undef main
#include <cstdint>
#include <cstdio>

int main() {
    using namespace cubic_fft;
    auto reference=[](uint32_t x,int k) {
        int64_t y=int64_t(x)*k%int64_t(p);
        if(y>int(p/2))y-=p;
        if(y<-int(p/2))y+=p;
        return int32_t(y);
    };
    for(uint32_t i=0;i<p;i+=8) {
        u32x8 x{i,i+1,i+2,i+3,i+4,i+5,i+6,i+7};
        auto a=centered_multiple<-5116>(x),b=centered_multiple<1611>(x);
        for(uint32_t j=0;j<8 && i+j<p;++j) {
            if(a[j]!=reference(i+j,-5116) || b[j]!=reference(i+j,1611)) {
                std::printf("Mismatch at %u\n",i+j);return 1;
            }
        }
    }
    std::printf("%u residues, %llu exact centered multiples matched\n",p,2ull*p);
}
