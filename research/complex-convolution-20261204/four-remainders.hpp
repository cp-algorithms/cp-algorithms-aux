// Read all four remainders from the same 8 words. Split the uint64_t sums
// after sixteen products, before adding a seventeenth could overflow.
std::array<remainder,4> fold_four(auto const& input,std::array<uint32_t,4> const& points) {
    using wide=simd<uint64_t,4>;
    constexpr size_t group=16;
    static_assert(uint64_t(prime-1)*(prime-1)<=UINT64_MAX/group);
    wide lo[4][2][block/8]{},hi[4][2][block/8]{};
    std::array<uint32_t,4> powers{1,1,1,1};
    for(size_t i=0;i<input.size();i+=block*group) {
        const size_t count=std::min(block*group,input.size()-i);
        const size_t rows=(count+block-1)/block;
        uint32_t weights[group][4];
        for(size_t row=0;row<rows;++row) {
            for(size_t q=0;q<4;++q) {
                weights[row][q]=powers[q];
                powers[q]=uint64_t(powers[q])*points[q]%prime;
            }
        }
        for(size_t j=0;j<block;j+=8) {
            wide even[4]{},odd[4]{};
            for(size_t row=0;row<rows;++row) {
                size_t k=i+row*block+j;
                u32x8 vals{};
                if(k+8<=i+count) std::memcpy(&vals,input.data()+k,sizeof(vals));
                else if(k<i+count) std::memcpy(&vals,input.data()+k,4*(i+count-k));
                auto ev=__m256i(vals),od=__m256i(wide(vals)>>32);
                for(size_t q=0;q<4;++q) {
                    auto multiplier=_mm256_set1_epi32(weights[row][q]);
                    even[q]+=wide(_mm256_mul_epu32(ev,multiplier));
                    odd[q]+=wide(_mm256_mul_epu32(od,multiplier));
                }
            }
            for(size_t q=0;q<4;++q) {
                lo[q][0][j/8]+=even[q]&UINT32_MAX;hi[q][0][j/8]+=even[q]>>32;
                lo[q][1][j/8]+=odd[q]&UINT32_MAX;hi[q][1][j/8]+=odd[q]>>32;
            }
        }
    }
    std::array<remainder,4> values;
    for(size_t q=0;q<4;++q)for(size_t j=0;j<block;++j) {
        auto l=lo[q][j%2][j/8][j/2%4],h=hi[q][j%2][j/8][j/2%4];
        values[q][j]=((static_cast<unsigned __int128>(h)<<32)+l)%prime;
    }
    return values;
}
