#undef main
#include <array>
#include <cassert>
#include <cstdio>
#include <random>
#include <vector>

using namespace product_check;

field_value multiply_reference(field_value x,field_value y) {
    std::array<uint64_t,5> z{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)z[i+j]=(z[i+j]+uint64_t(x[i])*y[j])%prime;
    for(int i=4;i>=3;--i) {
        z[i-2]=(z[i-2]+z[i])%prime;
        z[i-3]=(z[i-3]+2*z[i])%prime;
    }
    return {uint32_t(z[0]),uint32_t(z[1]),uint32_t(z[2])};
}
field_value original(field_value x,field_value s) {
    auto t=multiply_reference(s,s);
    for(int i=0;i<3;++i)t[i]=(uint64_t(t[i])*x[2]+uint64_t(s[i])*x[1]+(i==0?x[0]:0))%prime;
    return t;
}
int main() {
    std::mt19937 rng(834711);
    size_t advance=0,lanes=0,good=0,wrong=0,hidden=0;
    for(int trial=0;trial<180;++trial) {
        auto word=[&]()->uint32_t {return rng()%prime;};
        field_value s{word(),word(),word()};
        if(!s[1] && !s[2])s[1]=1;
        companion ring(s);
        for(int i=0;i<40;++i) {
            field_value x{word(),word(),word()};
            assert(original(ring.next(x),s)==multiply_reference(original(x,s),s));
            ++advance;
        }
        const size_t lengths[]={1,check_block-1,check_block,check_block+1,2*check_block-1,
                                7*check_block,16*check_block-1,16*check_block+3,47*check_block+5};
        size_t n=lengths[trial%9],m=2*check_block+1+trial%13;
        std::vector<uint32_t> a(n),b(m),c(n+m-1);
        for(auto& x:a)x=trial%3?word():prime-1;
        for(auto& x:b)x=trial%3?word():prime-1;
        for(size_t i=0;i<n;++i)for(size_t j=0;j<m;++j)c[i+j]=(c[i+j]+uint64_t(a[i])*b[j])%prime;
        std::vector<field_value> weights((c.size()+check_block-1)/check_block);
        weights[0]={1,0,0};
        for(size_t i=1;i<weights.size();++i)weights[i]=ring.next(weights[i-1]);
        auto fa=fold_blocks(a,weights),fb=fold_blocks(b,weights);
        for(size_t j=0;j<check_block;++j) {
            field_value value{};
            for(size_t k=(n+check_block-1)/check_block;k-->0;) {
                value=multiply_reference(value,s);
                if(j+k*check_block<n)value[0]=(value[0]+a[j+k*check_block])%prime;
            }
            assert(original(fa[j],s)==value);++lanes;
        }
        auto accepts=[&](auto const& z){return agrees(fa,fb,fold_blocks(z,weights),ring);};
        assert(accepts(c));++good;
        auto change=[&](auto& z,size_t i,uint32_t d){z[i]=(z[i]+d)%prime;};
        auto broken=c;
        change(broken,rng()%c.size(),1+word()%(prime-1));
        assert(!accepts(broken));++wrong;
        broken=c;change(broken,0,prime-1);change(broken,check_block,1);
        assert(!accepts(broken));++wrong;
        if(c.size()>3*check_block) {
            broken=c;
            for(int k=0;k<3;++k)change(broken,k*check_block,prime-ring.cube[k]);
            change(broken,3*check_block,1);
            assert(accepts(broken));++hidden;
            field_value other=s;other[0]=(other[0]+1)%prime;
            companion r2(other);assert(r2.cube!=ring.cube);
            for(size_t i=1;i<weights.size();++i)weights[i]=r2.next(weights[i-1]);
            assert(!agrees(fold_blocks(a,weights),fold_blocks(b,weights),fold_blocks(broken,weights),r2));
            ++wrong;
        }
    }
    std::printf("%zu field transitions, %zu folded coordinates, %zu products, %zu corruptions rejected, %zu constructed multiples accepted by their own cubic\n",
                advance,3*lanes,good,wrong,hidden);
}
