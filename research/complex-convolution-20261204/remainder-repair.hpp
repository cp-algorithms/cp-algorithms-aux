// One wrong coefficient at j+block*k contributes e*s^k to remainder class j.
// The ratio at two points gives k. A fresh independent check certifies repairs.
bool repair(auto& output,auto const& x,auto const& y,auto const& z,
            std::array<uint32_t,4> const& points) {
    if(points[0]==points[1])return false;
    remainder a{},b{};
    agrees(x[0],y[0],z[0],points[0],&a);
    agrees(x[1],y[1],z[1],points[1],&b);
    size_t errors=0;
    for(size_t j=0;j<block;++j) {
        if(bool(a[j])!=bool(b[j]))return false;
        errors+=a[j]!=0;
    }
    if(errors==0 || errors>8)return false;
    auto quotient=[](uint32_t u,uint32_t v) {
        return uint32_t(uint64_t(u)*arithmetic::power(v,prime-2)%prime);
    };
    auto ratio=quotient(points[1],points[0]);
    for(size_t j=0;j<block;++j)if(a[j]) {
        auto target=quotient(b[j],a[j]);
        size_t match=output.size();
        uint32_t power=1;
        for(size_t i=j;i<output.size();i+=block) {
            if(power==target) {
                if(match!=output.size())return false;
                match=i;
            }
            power=uint64_t(power)*ratio%prime;
        }
        if(match==output.size())return false;
        auto amplitude=quotient(a[j],arithmetic::power(points[0],match/block));
        auto value=output[match]+amplitude;
        output[match]=std::min(value,value-prime);
    }
    return true;
}
