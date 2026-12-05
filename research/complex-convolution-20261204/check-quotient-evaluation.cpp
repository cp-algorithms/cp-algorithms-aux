#undef main
#include <cassert>
#include <cstdio>
#include <random>

int main() {
    using namespace product_check;
    std::mt19937 rng(4170325);
    const std::array<uint32_t,3> points{0,prime-1,uint32_t(rng()%prime)};
    size_t folds=0, products=0, corrupt=0;
    for(size_t n:std::array<size_t,8>{0,1,block-1,block,block+1,16*block-1,16*block,16*block+9}) {
        std::vector<uint32_t> input(n);
        for(auto& x:input) x=rng()%prime;
        const auto observed=fold_three(input,points);
        for(size_t k=0;k<3;++k) {
            product_check::remainder expected{};
            for(size_t i=n;i--;) {
                auto& x=expected[i%block];
                x=(uint64_t(x)*points[k]+input[i])%prime;
            }
            assert(observed[k]==expected);
            folds+=block;
        }
    }
    for(size_t span:std::array<size_t,3>{11,block/2+1,block}) {
        product_check::remainder a{},b{};
        for(size_t i=0;i<span;++i) {
            a[i]=rng()%prime;
            b[i]=rng()%prime;
        }
        std::vector<unsigned __int128> exact(2*block);
        for(size_t i=0;i<span;++i) for(size_t j=0;j<span;++j)
            exact[i+j]+=uint64_t(a[i])*b[j];
        for(auto s:points) {
            product_check::remainder c{};
            for(size_t i=0;i<block;++i)
                c[i]=(uint64_t(exact[i]%prime)+s*uint64_t(exact[block+i]%prime))%prime;
            for(uint32_t t:{0u,1u,prime-1,uint32_t(rng()%prime)}) {
                assert(matches_at(a,b,c,s,t));++products;
                auto bad=c;
                bad[0]=(bad[0]+1)%prime;
                assert(!matches_at(a,b,bad,s,t));++corrupt;
                // Introduce exactly X-t. One evaluation is blind at t.
                bad=c;
                bad[0]=(bad[0]+prime-t)%prime;bad[1]=(bad[1]+1)%prime;
                assert(matches_at(a,b,bad,s,t));
                assert(!matches_at(a,b,bad,s,(t+1)%prime));++corrupt;
            }
        }
    }
    std::printf("%zu folded coordinates, %zu quotient products, %zu corrupted checks passed\n",folds,products,corrupt);
}
