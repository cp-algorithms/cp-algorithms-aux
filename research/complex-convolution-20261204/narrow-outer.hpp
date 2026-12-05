// A real input makes the first binary rotation (1+i)/sqrt(2). Fuse it with
// the lift, and unpack the last inverse butterfly while forming the result.
template<class Words> bool multiply_outer(Words& a,Words const& b,uint32_t ca,uint32_t cb) {
    const size_t n=a.size(),h=n/2;
    const uint32_t cc=uint64_t(ca)*cb%prime;
    Words answer(2*n);
    cvector x(0),y(0);
    x.r.resize(n/flen);y.r.resize(n/flen);
    std::array<uint32_t,2> carries{};
    for(size_t i=0;i<h;i+=8) {
        std::array<u32x8,2> u{shallow::load(a,i),shallow::load(a,h+i)};
        std::array<u32x8,2> v{shallow::load(b,i),shallow::load(b,h+i)};
        lift_halves(x,i,h,u[0]-ca,u[1]-ca);lift_halves(y,i,h,v[0]-cb,v[1]-cb);
        for(size_t j=0;j<2;++j) {
            auto inc=ca==cb ? arithmetic::mul(arithmetic::add(u[j],v[j]),ca)
                            : arithmetic::add(arithmetic::mul(u[j],cb),arithmetic::mul(v[j],ca));
            auto prefix=arithmetic::add(prefix_sums(arithmetic::sub(inc,u32x8{}+cc)),u32x8{}+carries[j]);
            shallow::save(answer,n+j*h+i,prefix);carries[j]=prefix[7];
        }
    }
    x.forward<true>();y.forward<true>();x.multiply<true>(y);
    const uint32_t total=(carries[0]+carries[1])%prime;
    const vftype scale=vz+double(flen)/n;
    for(size_t i=0;i<h;i+=8) {
        auto u=inverse_halves(x,i,h),v=inverse_halves(x,i+flen,h);
        for(size_t j=0;j<2;++j) {
            const size_t k=j*h+i;
            auto s=u[j]*scale,t=v[j]*scale;
            auto lo=__builtin_shufflevector(residue(real(s)),residue(real(t)),0,1,2,3,4,5,6,7);
            auto hi=__builtin_shufflevector(residue(imag(s)),residue(imag(t)),0,1,2,3,4,5,6,7);
            auto prefix=shallow::load(answer,n+k);
            if(j)prefix=arithmetic::add(prefix,u32x8{}+carries[0]);
            shallow::save(answer,k,arithmetic::add(lo,prefix));
            shallow::save(answer,n+k,arithmetic::add(hi,arithmetic::sub(u32x8{}+total,prefix)));
        }
    }
    answer.resize(2*n-1);
    if(!product_check::certified(a,b,answer))return false;
    a.swap(answer);return true;
}
