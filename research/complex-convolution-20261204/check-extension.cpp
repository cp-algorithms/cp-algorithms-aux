#undef main
#include <array>
#include <cassert>
#include <cstdio>
#include <random>
#include <vector>

using product_check::field_value;
using product_check::prime;

field_value reference_multiply(field_value a,field_value b) {
    std::array<uint64_t,5> coefficients{};
    for(size_t i=0;i<a.size();++i)for(size_t j=0;j<b.size();++j) {
        coefficients[i+j]=(coefficients[i+j]+uint64_t(a[i])*b[j])%prime;
    }
    for(int i=4;i>=3;--i) {
        coefficients[i-2]=(coefficients[i-2]+coefficients[i])%prime;
        coefficients[i-3]=(coefficients[i-3]+2*coefficients[i])%prime;
    }
    return {uint32_t(coefficients[0]),uint32_t(coefficients[1]),uint32_t(coefficients[2])};
}

int main() {
    using namespace product_check;
    std::mt19937 rng(582997);
    auto draw=[&] {return uint32_t(rng()%prime);};
    size_t products=0,evaluations=0,rejected=0;
    for(size_t i=0;i<10000;++i) {
        field_value a{draw(),draw(),draw()}, b{draw(),draw(),draw()};
        if(i==0)a=b={prime-1,prime-1,prime-1};
        assert(times(a,b)==reference_multiply(a,b));
        ++products;
    }
    for(size_t n:{0,1,2,7,8,9,63,64,65,255,256,257,511,512,513,1023,1024,1025,4095,4096,4097,524288,1048575}) {
        std::vector<uint32_t> a(n);
        for(auto& v:a)v=draw();
        std::array<field_value,4> points{{{0,0,0},{1,0,0},{0,1,0},{draw(),draw(),draw()}}};
        for(auto point:points) {
            field_value value{};
            for(size_t i=n;i-->0;) {
                value=reference_multiply(value,point);
                value[0]=(uint64_t(value[0])+a[i])%prime;
            }
            auto weights=block_powers(point,(n+check_block-1)/check_block);
            assert(evaluate(a,point,weights)==value);
            ++evaluations;
        }
    }
    for(size_t run=0;run<128;++run) {
        std::vector<uint32_t> a(43),b(21),c(a.size()+b.size()-1);
        for(auto& x:a)x=draw();
        for(auto& y:b)y=draw();
        for(size_t i=0;i<a.size();++i)for(size_t j=0;j<b.size();++j)
            c[i+j]=(c[i+j]+uint64_t(a[i])*b[j])%prime;
        assert(certified(a,b,c));
        auto k=run%c.size();
        c[k]=(c[k]+1)%prime;
        assert(!certified(a,b,c));
        ++rejected;
    }
    std::printf("%zu field products, %zu scalar Horner comparisons, %zu corrupted products rejected\n",products,evaluations,rejected);
}
