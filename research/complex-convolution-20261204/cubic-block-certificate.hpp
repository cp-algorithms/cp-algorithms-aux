// In the basis 1,s,s², multiplying by s needs only its three cubic coefficients.
struct companion {
    field_value cube, fourth;

    field_value next(field_value x) const {
        return {uint32_t(uint64_t(x[2])*cube[0]%prime),
                uint32_t((uint64_t(x[2])*cube[1]+x[0])%prime),
                uint32_t((uint64_t(x[2])*cube[2]+x[1])%prime)};
    }
    explicit companion(field_value s) {
        // In the original basis t³=t+2, Tr(1)=3, Tr(t)=0, Tr(t²)=2.
        auto trace=[](field_value x){return (3ull*x[0]+2ull*x[2])%prime;};
        auto square=times(s,s);
        uint64_t a=trace(s), b=trace(square), c=trace(times(square,s));
        uint64_t second=((a*a+prime-b)%prime)*((prime+1ull)/2)%prime;
        constexpr uint64_t third_inverse=(prime+1ull)/3;
        static_assert(3*third_inverse%prime==1);
        uint64_t third=((c+prime-a*b%prime+second*a)%prime)*third_inverse%prime;
        cube={uint32_t(third),uint32_t((prime-second)%prime),uint32_t(a)};
        fourth=next(cube);
    }
    field_value reduce(std::array<unsigned __int128,5> const& sums) const {
        uint64_t a=sums[3]%prime,b=sums[4]%prime;
        field_value value;
        for(size_t j=0;j<3;++j) value[j]=(uint64_t(sums[j]%prime)+a*cube[j]+b*fourth[j])%prime;
        return value;
    }
};

using folded=std::array<field_value,check_block>;
bool agrees(folded const& a,folded const& b,folded const& c,companion const& ring) {
    std::array<std::array<unsigned __int128,5>,2*check_block> sums{};
    for(size_t i=0;i<check_block;++i) for(size_t j=0;j<check_block;++j) {
        auto& z=sums[i+j];
        auto x=a[i],y=b[j];
        for(size_t l=0;l<3;++l)for(size_t m=0;m<3;++m)z[l+m]+=uint64_t(x[l])*y[m];
    }
    for(size_t j=0;j<check_block;++j) {
        auto lo=ring.reduce(sums[j]), hi=ring.next(ring.reduce(sums[j+check_block]));
        for(size_t k=0;k<3;++k)if((lo[k]+hi[k])%prime!=c[j][k])return false;
    }
    return true;
}

// Each non-base s in F_(p³) has exactly three conjugates. Their common
// minimal polynomial f gives the check modulo f(X^B). Distinct f give
// coprime divisors of degree 3B. Uniform sampling bounds false acceptance
// of a fixed wrong product by degree(error)/(B*p³); rejected draws fall back.
bool certified(auto const& a,auto const& b,auto const& c) {
    if(c.size()!=a.size()+b.size()-1) return false;
    std::array<uint64_t,3> words;
    if(::getentropy(words.data(),sizeof(words))!=0) return false;
    constexpr uint64_t limit=UINT64_MAX-UINT64_MAX%prime;
    field_value s;
    for(size_t j=0;j<3;++j) {
        if(words[j]>=limit)return false;
        s[j]=words[j]%prime;
    }
    if(!s[1] && !s[2])return false;
    companion ring(s);
    std::vector<field_value> weights((c.size()+check_block-1)/check_block);
    weights[0]={1,0,0};
    for(size_t j=1;j<weights.size();++j)weights[j]=ring.next(weights[j-1]);
    return agrees(fold_blocks(a,weights),fold_blocks(b,weights),fold_blocks(c,weights),ring);
}
