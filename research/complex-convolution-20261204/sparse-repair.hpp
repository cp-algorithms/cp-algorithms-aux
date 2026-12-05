// Reducing X^B to 1+e with e^2=0 gives the sum and first moment of
// coefficients in each residue class. For one error at j+B*k their ratio
// is k. The caller independently certifies the complete corrected result.
template<size_t B> bool repair_sparse(auto const& a,auto const& b,auto& candidate) {
    constexpr uint32_t p=product_check::prime;
    if(candidate.size()>1u<<20 || candidate.size()!=a.size()+b.size()-1)return false;
    auto moments=[](auto const& v) {
        std::array<uint64_t,B> sum{},moment{};
        constexpr uint64_t rows=((1u<<20)+B-1)/B;
        static_assert((rows*(rows-1)/2)*(p-1)<UINT64_MAX);
        for(size_t i=0,k=0;i<v.size();i+=B,++k) {
            size_t count=std::min(B,v.size()-i);
            for(size_t j=0;j<count;++j) {
                uint32_t x=v[i+j];
                sum[j]+=x;
                moment[j]+=k*x;
            }
        }
        std::array<std::array<uint32_t,B>,2> reduced;
        for(size_t j=0;j<B;++j) {
            reduced[0][j]=sum[j]%p;
            reduced[1][j]=moment[j]%p;
        }
        return reduced;
    };
    auto x=moments(a),y=moments(b),z=moments(candidate);
    using wide=unsigned __int128;
    std::array<wide,2*B> sums{},moments_of_product{};
    for(size_t i=0;i<B;++i) for(size_t j=0;j<B;++j) {
        sums[i+j]+=uint64_t(x[0][i])*y[0][j];
        moments_of_product[i+j]+=uint64_t(x[0][i])*y[1][j]+uint64_t(x[1][i])*y[0][j];
    }
    std::array<std::pair<size_t,uint32_t>,B> corrections;
    size_t count=0;
    for(size_t j=0;j<B;++j) {
        uint32_t e=(sums[j]+sums[B+j]+p-z[0][j])%p;
        uint32_t m=(moments_of_product[j]+moments_of_product[B+j]+sums[B+j]+p-z[1][j])%p;
        if(!e) {
            if(m)return false;
            continue;
        }
        uint64_t k=m*cp_algo::math::fft::pow_mod(e,p-2,p)%p;
        size_t pos=j+B*k;
        if(pos>=candidate.size())return false;
        corrections[count++]={pos,e};
    }
    for(size_t i=0;i<count;++i) {
        auto [pos,delta]=corrections[i];
        uint32_t value=candidate[pos]+delta;
        candidate[pos]=value<p ? value : value-p;
    }
    return true;
}
