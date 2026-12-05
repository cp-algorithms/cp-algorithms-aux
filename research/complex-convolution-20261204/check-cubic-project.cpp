#undef main
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <random>

int main() {
    using namespace cubic_fft;
    std::mt19937_64 rng(109337);
    size_t checks=0, inside=0;
    for(size_t i=0;i<200000;++i) {
        std::array<vftype,3> raw;
        for(auto& v:raw)for(size_t l=0;l<4;++l) {
            int64_t sign=rng()&1 ? -1 : 1;
            switch(i%7) {
            case 0:v[l]=sign*std::ldexp(double(rng()>>11)*0x1p-53,60);break;
            case 1:v[l]=sign*(0x1p51+0.5*(int(rng()%11)-5));break;
            case 2:v[l]=sign*(double(rng()%(1ull<<49))+0.5);break;
            case 3:v[l]=sign*(double((rng()%1000000)*p)+int(rng()%5)-2);break;
            case 4:v[l]=sign*(double((rng()%2147483600ull)*p));break;
            case 5:v[l]=sign*(double(rng()%100)+0.25*double(rng()%4));break;
            default:v[l]=sign*double(rng()%(1ull<<50));break;
            }
        }
#ifdef CHECK_SIGNED
        std::array<u32x8,3> d;
        for(size_t j=0;j<3;++j) {
            auto v=signed_residue(raw[j]);d[j]=__builtin_shufflevector(v,v,0,1,2,3,0,1,2,3);
        }
        auto ra=project_three<0>(d),rb=project_three<1>(d);
        std::array<u32x4,2> result{__builtin_shufflevector(ra,ra,0,1,2,3),__builtin_shufflevector(rb,rb,0,1,2,3)};
#else
        auto result=direct_projection(raw);
#endif
        bool fast=true;
        for(auto v:raw)for(size_t l=0;l<4;++l)fast &= std::abs(v[l])<0x1p51;
        inside+=fast;
        for(size_t k=0;k<2;++k)for(size_t l=0;l<4;++l) {
            __int128 total=0;
            for(size_t j=0;j<3;++j) total+=__int128(int64_t(std::nearbyint(raw[j][l])))*projection[k][j];
            uint32_t want=(total%p+p)%p;
            if(result[k][l]!=want) {
                std::fprintf(stderr,"At batch %zu, row %zu, lane %zu: %u vs %u\n",i,k,l,result[k][l],want);
                return 1;
            }
            ++checks;
        }
    }
    std::printf("%zu residues matched signed 128-bit projection; %zu of 200000 batches inside fast bound\n",checks,inside);
}
