// If B|n then X^n equals s^(n/B) modulo X^B-s. Use the same rows of
// powers for a, b and both halves of the tentative product.
template<class Words>
bool certified_halves(Words const& a,Words const& b,Words& c) {
    using wide=simd<uint64_t,4>;
    constexpr size_t group=16;
    static_assert(uint64_t(prime-1)*(prime-1)<=UINT64_MAX/group);
    const size_t n=a.size();
    assert(n==b.size() && c.size()==2*n && n%(block*group)==0);
    c.back()=0;
    std::array<uint64_t,4> random;
    if(::getentropy(random.data(),sizeof(random))!=0)return false;
    std::array<uint32_t,4> points,powers{1,1,1,1};
    for(size_t q=0;q<4;++q)points[q]=1+random[q]%(prime-1);
    struct limbs {wide low[4][2][block/8]{},high[4][2][block/8]{};};
    std::array<limbs,4> sums;
    const uint32_t* input[4]={a.data(),b.data(),c.data(),c.data()+n};
    for(size_t i=0;i<n;i+=group*block) {
        uint32_t weight[group][4];
        for(size_t row=0;row<group;++row)for(size_t q=0;q<4;++q) {
            weight[row][q]=powers[q];
            powers[q]=uint64_t(powers[q])*points[q]%prime;
        }
        for(size_t source=0;source<4;++source)for(size_t j=0;j<block;j+=8) {
            wide even[4]{},odd[4]{};
            for(size_t row=0;row<group;++row) {
                u32x8 v;std::memcpy(&v,input[source]+i+row*block+j,sizeof(v));
                for(size_t q=0;q<4;++q) {
                    auto s=_mm256_set1_epi32(weight[row][q]);
                    even[q]+=wide(_mm256_mul_epu32(__m256i(v),s));
                    odd[q]+=wide(_mm256_mul_epu32(__m256i(wide(v)>>32),s));
                }
            }
            for(size_t q=0;q<4;++q) {
                auto& z=sums[source];
                z.low[q][0][j/8]+=even[q]&UINT32_MAX;z.high[q][0][j/8]+=even[q]>>32;
                z.low[q][1][j/8]+=odd[q]&UINT32_MAX;z.high[q][1][j/8]+=odd[q]>>32;
            }
        }
    }
    for(size_t q=0;q<4;++q) {
        std::array<remainder,4> value;
        for(size_t source=0;source<4;++source)for(size_t j=0;j<block;++j) {
            auto const& z=sums[source];
            auto l=z.low[q][j%2][j/8][j/2%4],h=z.high[q][j%2][j/8][j/2%4];
            value[source][j]=((static_cast<unsigned __int128>(h)<<32)+l)%prime;
        }
        for(size_t j=0;j<block;++j)
            value[2][j]=(value[2][j]+uint64_t(powers[q])*value[3][j])%prime;
        if(!agrees(value[0],value[1],value[2],points[q]))return false;
    }
    return true;
}
