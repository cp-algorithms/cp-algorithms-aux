// For a shared midpoint c the correction at k is c times the prefix of
// (a_i-c)+(b_i-c), plus (k+1)c^2. Accumulate small signed deviations
// without modular reductions inside a chunk, keeping the chunk carry reduced.
template<size_t chunk> uint32_t bounded_prefix(auto const& a,auto const& b,auto& answer,
                                               cvector& x,cvector& y,uint32_t center,uint32_t cc) {
    u32x8 offsets;
    for(size_t j=0;j<8;++j)offsets[j]=uint64_t(j+1)*cc%prime;
    auto advance=u32x8{}+offsets[7],zero=u32x8{};
    uint32_t total=0;
    for(size_t begin=0;begin<a.size();begin+=chunk) {
        uint32_t running=0;
        auto position=arithmetic::add(offsets,u32x8{}+total);
        size_t end=std::min(a.size(),begin+chunk);
        for(size_t i=begin;i<end;i+=8) {
            auto u=shallow::load(a,i),v=shallow::load(b,i);
            lift(x,i,u,center);lift(y,i,v,center);
            auto prefix=(u-center)+(v-center);
            prefix+=__builtin_shufflevector(prefix,zero,8,0,1,2,3,4,5,6);
            prefix+=__builtin_shufflevector(prefix,zero,8,8,0,1,2,3,4,5);
            prefix+=__builtin_shufflevector(prefix,zero,8,8,8,8,0,1,2,3);
            prefix+=running;
            running=prefix[7];
            // Each exact prefix lies strictly between -p and p. The unsigned
            // Montgomery product accepts prefix+p < 2p since 2p < 2^32.
            auto correction=arithmetic::add(arithmetic::mul(prefix+prime,center),position);
            shallow::save(answer,a.size()+i,correction);
            total=correction[7];
            position=arithmetic::add(position,advance);
        }
    }
    return total;
}
