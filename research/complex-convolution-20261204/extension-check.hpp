// F_p[t]/(t^3-t-2). For p=1,000,000,007 this cubic has gcd 1 with t^p-t.
static_assert(prime==1000000007);
using field_value=std::array<uint32_t,3>;
field_value times(field_value x,field_value y) {
    auto term=[&](unsigned i,unsigned j){return uint64_t(x[i])*y[j];};
    auto d0=term(0,0), d1=term(0,1)+term(1,0), d2=term(0,2)+term(1,1)+term(2,0);
    auto d3=term(1,2)+term(2,1), d4=term(2,2);
    static_assert(uint64_t(prime-1)*(prime-1)<=UINT64_MAX/6);
    return {uint32_t((d0+2*d3)%prime),uint32_t((d1+d3+2*d4)%prime),uint32_t((d2+d4)%prime)};
}

constexpr size_t check_block=EXTENSION_BLOCK;
auto block_powers(field_value point,size_t count) {
    auto step=point;
    static_assert(std::has_single_bit(check_block));
    for(size_t k=1;k<check_block;k*=2)step=times(step,step);
    std::vector<field_value> weights(count);
    if(count)weights[0]={1,0,0};
    for(size_t i=1;i<count;++i)weights[i]=times(weights[i-1],step);
    return weights;
}

field_value evaluate(auto const& input,field_value point,std::span<const field_value> weights) {
    using wide=simd<uint64_t,4>;
    constexpr size_t group=16;
    static_assert(uint64_t(prime-1)*(prime-1)<=UINT64_MAX/group);
    wide lo[3][2][check_block/8]{},hi[3][2][check_block/8]{};
    for(size_t i=0;i<input.size();i+=check_block*group) {
        size_t count=std::min(check_block*group,input.size()-i);
        size_t rows=(count+check_block-1)/check_block;
        for(size_t j=0;j<check_block;j+=8) {
            wide even[3]{},odd[3]{};
            for(size_t row=0;row<rows;++row) {
                size_t k=i+row*check_block+j;
                u32x8 words{};
                if(k+8<=i+count)std::memcpy(&words,input.data()+k,sizeof(words));
                else if(k<i+count)std::memcpy(&words,input.data()+k,4*(i+count-k));
                auto const& w=weights[i/check_block+row];
                for(size_t q=0;q<3;++q) {
                    auto m=_mm256_set1_epi32(w[q]);
                    even[q]+=wide(_mm256_mul_epu32(__m256i(words),m));
                    odd[q]+=wide(_mm256_mul_epu32(__m256i(wide(words)>>32),m));
                }
            }
            for(size_t q=0;q<3;++q) {
                lo[q][0][j/8]+=even[q]&UINT32_MAX;hi[q][0][j/8]+=even[q]>>32;
                lo[q][1][j/8]+=odd[q]&UINT32_MAX;hi[q][1][j/8]+=odd[q]>>32;
            }
        }
    }
    field_value result{};
    for(size_t j=std::min(input.size(),check_block);j-->0;) {
        result=times(point,result);
        for(size_t q=0;q<3;++q) {
            auto l=lo[q][j%2][j/8][j/2%4],h=hi[q][j%2][j/8][j/2%4];
            uint32_t digit=((static_cast<unsigned __int128>(h)<<32)+l)%prime;
            result[q]+=digit;
            if(result[q]>=prime)result[q]-=prime;
        }
    }
    return result;
}

// For a fixed wrong product the error has at most degree(error) roots in F_(p^3).
// Draw the three coordinates independently and uniformly after obtaining the product.
bool certified(auto const& a,auto const& b,auto const& c) {
    if(c.size()!=a.size()+b.size()-1)return false;
    std::array<uint64_t,3> words;
    if(::getentropy(words.data(),sizeof(words))!=0)return false;
    field_value point;
    constexpr uint64_t limit=UINT64_MAX-UINT64_MAX%prime;
    for(size_t i=0;i<3;++i) {
        if(words[i]>=limit)return false;
        point[i]=words[i]%prime;
    }
    auto weights=block_powers(point,(c.size()+check_block-1)/check_block);
    return times(evaluate(a,point,weights),evaluate(b,point,weights))==evaluate(c,point,weights);
}
