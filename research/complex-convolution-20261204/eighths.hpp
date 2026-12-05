namespace eighths {
using namespace shallow;

// Rotate by exp(±i*pi/4) or its third power without a general complex multiply.
template<size_t k,bool inverse> vpoint rotate(vpoint z) {
    if constexpr (k==0) return z;
    const auto iz = inverse ? -vi(z) : vi(z);
    if constexpr (k==2) return iz;
    const vftype c = vz + std::numbers::sqrt2 / 2;
    if constexpr (k==1) return (z+iz)*c;
    return (iz-z)*c;
}

template<bool odd,uint32_t p>
void fold(auto const& input, size_t h, auto& dest, u64x4 seed,
          typename quadratic<modint<p>>::lattice const& basis) {
    std::array<u64x4,4> states{seed};
    for (size_t k=1; k<4; ++k) states[k]=jump_half(states[k-1],h/8);
    for (size_t i=0; i<h; i+=8) {
        std::array<std::array<vpoint,2>,4> digits{};
        for (size_t k=0; k<4; ++k) {
            if (k*h+i<input.size()) digits[k]=linear_lift_eight<p,true>(input,k*h+i,states[k],basis);
        }
        for (size_t j=0; j<2; ++j) {
            auto a=digits[0][j],b=digits[1][j],c=digits[2][j],d=digits[3][j];
            if constexpr (odd) {
                b=rotate<1,false>(b); c=rotate<2,false>(c); d=rotate<3,false>(d);
            }
            const size_t pos=i/flen+j;
            auto ac=a+c, bd=b+d, amc=a-c, bmd=vi(b-d);
            dest[0][pos]=ac+bd; dest[2][pos]=ac-bd;
            dest[1][pos]=amc+bmd; dest[3][pos]=amc-bmd;
        }
    }
}

template<uint32_t p> bool multiply(auto& a, auto const& b) {
    const size_t need=a.size()+b.size()-1, n=std::bit_ceil(need), h=n/8;
    if (n<(1u<<16) || n>(1u<<20) || std::max(a.size(),b.size())>n/2) return false;
    using Q=quadratic<modint<p>>;
    Q::init();
    const typename Q::lattice basis;
    const auto sa=Q::seed(), sb=Q::seed();
    std::remove_reference_t<decltype(a)> answer(n);
    std::array<spectrum_vector,4> left,right;
    for (auto& v:left) v.resize(h/flen);
    for (auto& v:right) v.resize(h/flen);
    const vftype scale=vz+double(flen)/(4*h);
    auto run=[&]<bool odd>() {
        fold<odd,p>(a,h,left,sa,basis);
        fold<odd,p>(b,h,right,sb,basis);
        [&]<size_t... k>(std::index_sequence<k...>) {
            (multiply_quarter<2*k+odd>(left[k],right[k]),...);
        }(std::make_index_sequence<4>());
        for (size_t j=0; j<h; j+=flen) {
            const size_t at=j/flen;
            auto l=left[0][at]+left[2][at], m=left[1][at]+left[3][at];
            auto s=left[0][at]-left[2][at], t=vi(left[3][at]-left[1][at]);
            auto put=[&]<size_t k>(vpoint z) {
                if constexpr (odd) z=rotate<k,true>(z);
                auto u=Q::template project<false>(z*scale,false,basis);
                const size_t index=k*h+j;
                if constexpr (!odd) std::memcpy(answer.data()+index,&u,sizeof(u));
                else {
                    // The even phases give C_k+C_(k+4); the odd phases give their difference.
                    u32x4 v;
                    std::memcpy(&v,answer.data()+index,sizeof(v));
                    auto sum=v+u; sum-=u32x4(sum>=p)&p;
                    auto low=(sum+(sum&1)*p)>>1;
                    auto high=v+p-low; high-=u32x4(high>=p)&p;
                    std::memcpy(answer.data()+index,&low,sizeof(low));
                    std::memcpy(answer.data()+index+4*h,&high,sizeof(high));
                }
            };
            put.template operator()<0>(l+m); put.template operator()<2>(l-m);
            put.template operator()<1>(s+t); put.template operator()<3>(s-t);
        }
    };
    run.template operator()<false>();
    run.template operator()<true>();
    answer.resize(need);
    if (!product_check::certified(a,b,answer)) return false;
    a.swap(answer);
    return true;
}
}
