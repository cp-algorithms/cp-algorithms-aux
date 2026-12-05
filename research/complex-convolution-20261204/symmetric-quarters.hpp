namespace digit_quarters {
using namespace shallow;
using i32x8 = simd<int32_t,8>;

template<uint32_t p> struct digits {
    static constexpr bool binary = p==998244353;
    static constexpr int32_t radix = binary ? 32768 : 50000;
    static constexpr int32_t divisor = binary ? 119 : 2;
    static constexpr int32_t norm = binary ? 128 : 35;
    static constexpr double unit = std::sqrt(double(norm)/divisor);
    static_assert((uint64_t(radix)*radix*divisor+norm)%p==0);

    static u32x8 split(u32x8 words) {
        auto x=i32x8(words)-i32x8(u32x8(words>p/2)&p);
        constexpr int32_t bias=(int32_t(p/2)/radix+1)*radix;
        auto hi=i32x8(u32x8(x+bias+radix/2)/uint32_t(radix))-bias/radix;
        auto lo=x-hi*radix;
        return (u32x8(lo)&65535u)|(u32x8(hi)<<16);
    }
    static auto unpack(u32x8 word) {
        auto lo=i32x8(word<<16)>>16, hi=i32x8(word)>>16;
        auto convert=[](i32x4 l,i32x4 h)->vpoint {
            return {__builtin_convertvector(l,vftype),__builtin_convertvector(h,vftype)*unit};
        };
        return std::array{convert(__builtin_shufflevector(lo,lo,0,1,2,3),__builtin_shufflevector(hi,hi,0,1,2,3)),
                          convert(__builtin_shufflevector(lo,lo,4,5,6,7),__builtin_shufflevector(hi,hi,4,5,6,7))};
    }
    static u32x4 project(vpoint z) {
        auto reduce=[](vftype x) {
            auto q=round(x*(1.0/p));
            return vftype(_mm256_fnmadd_pd(__m256d(q),_mm256_set1_pd(p),__m256d(x)));
        };
        auto r=round(real(z)*divisor), i=reduce(round(imag(z)*(1.0/unit)));
        if constexpr (binary) r=32768*i-8388608*reduce(r);
        else r+=100000*i;
        r=reduce(r);
        auto v=u32x4(_mm256_cvttpd_epi32(__m256d(r<0?r+p:r)));
        if constexpr (!binary) v=(v+(v&1)*p)>>1;
        return v;
    }
};

template<uint32_t p,bool cache> bool multiply(auto& a, auto const& b) {
    const size_t need=a.size()+b.size()-1, n=std::bit_ceil(need), h=n/4;
    if (n<(1u<<14) || n>(1u<<20) || (std::countr_zero(n)&1) || std::max(a.size(),b.size())>2*h) return false;
    using D=digits<p>;
    using A=arithmetic<p>;
    std::remove_reference_t<decltype(a)> answer(n);
    spectrum_vector first(h/flen),right(h/flen),plus(h/flen),minus(h/flen);
    for (size_t i=0; i<h; i+=8) {
        auto u=D::unpack(D::split(load(a,i))), v=D::unpack(D::split(load(a,h+i)));
        auto w0=D::split(load(b,i)), w1=D::split(load(b,h+i));
        if constexpr (cache) { save(answer,i,w0); save(answer,h+i,w1); }
        auto x=D::unpack(w0),y=D::unpack(w1);
        for (size_t j=0; j<2; ++j) {
            size_t k=i/flen+j;
            plus[k]=u[j]; minus[k]=v[j]; first[k]=u[j]+v[j]; right[k]=x[j]+y[j];
        }
    }
    auto read=[&](size_t i) {
        if constexpr (cache) return D::unpack(load(answer,i));
        else return D::unpack(D::split(load(b,i)));
    };
    auto project=[&](auto z,size_t k) {
        auto x=D::project(z(k)),y=D::project(z(k+1));
        return __builtin_shufflevector(x,y,0,1,2,3,4,5,6,7);
    };
    const vftype scale=vz+double(flen)/h;
    multiply_quarter<0>(first,right);
    for (size_t i=0; i<h; i+=8) {
        size_t k=i/flen;
        save(answer,3*h+i,project([&](size_t j){return first[j]*scale;},k));
        auto x=read(i),y=read(h+i);
        for (size_t j=0; j<2; ++j) {
            auto u=plus[k+j],v=minus[k+j];
            first[k+j]=u-v; plus[k+j]=u+vi(v); minus[k+j]=u-vi(v); right[k+j]=x[j]-y[j];
        }
    }
    multiply_quarter<4>(first,right);
    for (size_t i=0; i<h; i+=8) {
        size_t k=i/flen;
        auto positive=load(answer,3*h+i),negative=project([&](size_t j){return first[j]*scale;},k);
        auto x=read(i),y=read(h+i);
        for (size_t j=0; j<2; ++j) {
            right[k+j]=x[j]+vi(y[j]); first[k+j]=x[j]-vi(y[j]);
        }
        save(answer,i,A::half(A::add(positive,negative)));
        save(answer,3*h+i,A::half(A::sub(positive,negative)));
    }
    multiply_quarter<2>(plus,right); multiply_quarter<6>(minus,first);
    for (size_t i=0; i<h; i+=8) {
        const size_t k=i/flen;
        auto e=load(answer,i),o=load(answer,3*h+i);
        auto s=project([&](size_t j){return (plus[j]+minus[j])*(scale*0.5);},k);
        auto t=project([&](size_t j){return vi(minus[j]-plus[j])*(scale*0.5);},k);
        save(answer,i,A::half(A::add(e,s))); save(answer,2*h+i,A::half(A::sub(e,s)));
        save(answer,h+i,A::half(A::add(o,t))); save(answer,3*h+i,A::half(A::sub(o,t)));
    }
    answer.resize(need);
    if (!product_check::certified(a,b,answer)) return false;
    a.swap(answer);
    return true;
}
}
