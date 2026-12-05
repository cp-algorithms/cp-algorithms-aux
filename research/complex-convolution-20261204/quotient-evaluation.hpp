// For a,b of degree less than B, a*b = low + X^B*high. The suffix
// recurrence evaluates high(t) directly, without forming the block product.
bool matches_at(remainder const& a,remainder const& b,remainder const& c,uint32_t s,uint32_t t) {
    uint64_t av=0,bv=0,cv=0;
    unsigned __int128 upper=0;
    for(size_t i=0;i<block;++i) {
        const size_t j=block-1-i;
        upper+=uint64_t(a[i])*bv;
        av=(av*t+a[j])%prime;
        bv=(bv*t+b[j])%prime;
        cv=(cv*t+c[j])%prime;
    }
    uint64_t power=t;
    static_assert(std::has_single_bit(block));
    for(size_t k=1;k<block;k*=2)power=power*power%prime;
    uint64_t factor=(s+prime-power)%prime;
    return (av*bv+factor*uint64_t(upper%prime))%prime==cv;
}

// For each s, first reduce all three operands modulo X^B-s. Among distinct
// values of s, at most floor(deg(error)/B) can hide any fixed nonzero error.
// Otherwise two fresh t's miss the remaining polynomial with probability at
// most ((B-1)/p)^2. Three independent triples give the cube of their sum.
bool certified(auto const& a,auto const& b,auto const& c) {
    if(c.size()!=a.size()+b.size()-1)return false;
    std::array<uint64_t,9> random;
    if(::getentropy(random.data(),sizeof(random)))return false;
    constexpr uint64_t limit=UINT64_MAX-UINT64_MAX%prime;
    for(auto& value:random) {
        if(value>=limit)return false;
        value%=prime;
    }
    std::array<uint32_t,3> points{uint32_t(random[0]),uint32_t(random[3]),uint32_t(random[6])};
    auto x=fold_three(a,points),y=fold_three(b,points),z=fold_three(c,points);
    for(size_t i=0;i<3;++i) {
        for(size_t j=1;j<=2;++j) {
            if(!matches_at(x[i],y[i],z[i],points[i],random[3*i+j]))return false;
        }
    }
    return true;
}
