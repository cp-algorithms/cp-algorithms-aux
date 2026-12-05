#undef main
#include <cassert>
#include <cstdio>
#include <random>

template<size_t B> void check(size_t& repaired,size_t& collisions) {
    constexpr uint32_t p=product_check::prime;
    std::mt19937 rng(610941+B);
    for(size_t trial=0;trial<12;++trial) {
        size_t n=trial==11 ? size_t(1)<<19 : 157+rng()%550;
        size_t m=trial==11 ? n : 100+rng()%550;
        std::vector<uint32_t> a(n),b(m),exact(n+m-1);
        if(trial==11) {
            std::fill(a.begin(),a.end(),p-1);std::fill(b.begin(),b.end(),p-1);
            for(size_t j=0;j<exact.size();++j)exact[j]=std::min(j+1,exact.size()-j);
        } else {
            for(auto& v:a)v=rng()%p;
            for(auto& v:b)v=rng()%p;
            for(size_t i=0;i<n;++i)for(size_t j=0;j<m;++j)
                exact[i+j]=(exact[i+j]+uint64_t(a[i])*b[j])%p;
        }
        auto correct=exact;
        assert(cubic_fft::repair_sparse<B>(a,b,correct) && correct==exact);
        for(size_t j=0;j<std::min(B,exact.size());++j) {
            size_t slots=(exact.size()-1-j)/B+1;
            size_t pos=j+B*(rng()%slots);
            correct[pos]=(correct[pos]+1+rng()%(p-1))%p;
        }
        assert(cubic_fft::repair_sparse<B>(a,b,correct) && correct==exact);
        repaired+=std::min(B,exact.size());
        auto corrupt=exact;
        corrupt[0]=(corrupt[0]+1)%p;
        if(B<exact.size()) {
            corrupt[B]=(corrupt[B]+p-1)%p;
            auto saved=corrupt;
            assert(!cubic_fft::repair_sparse<B>(a,b,corrupt) && corrupt==saved);
            ++collisions;
        }
        if(2*B>=exact.size())continue;
        // This error has vanishing sum and first moment. The separate
        // binomial check at a known point still rejects the wrong product.
        corrupt=exact;
        corrupt[0]=(corrupt[0]+1)%p;
        corrupt[B]=(corrupt[B]+p-2)%p;
        corrupt[2*B]=(corrupt[2*B]+1)%p;
        assert(cubic_fft::repair_sparse<B>(a,b,corrupt) && corrupt!=exact);
        auto at_two=[](auto const& v){return product_check::fold(v,2);};
        assert(!product_check::agrees(at_two(a),at_two(b),at_two(corrupt),2));
        ++collisions;
    }
}
int main() {
    size_t repaired=0,collisions=0;
    check<127>(repaired,collisions);check<257>(repaired,collisions);
    std::printf("%zu planted coefficient errors repaired, %zu collision checks passed\n",repaired,collisions);
}
