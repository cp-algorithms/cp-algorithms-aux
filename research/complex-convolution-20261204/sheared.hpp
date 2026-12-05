namespace packed_fft {
using namespace shallow;
using lanes = simd<int32_t,8>;
struct pair { lanes re, im; };

// Two integer shears map the three possible lift extremes and their negatives
// inside the signed 16-bit square. Undo them in reverse order when loading.
template<uint32_t p> u32x8 encode(pair z) {
    if constexpr (p==1000000007) { z.im-=(3*z.re)>>3; z.re+=(5*z.im)>>2; }
    else z.re+=z.im>>3;
    return (u32x8(z.re)&65535)|(u32x8(z.im)<<16);
}
template<uint32_t p> pair decode(u32x8 w) {
    pair z{lanes(w<<16)>>16,lanes(w)>>16};
    if constexpr (p==1000000007) { z.re-=(5*z.im)>>2; z.im+=(3*z.re)>>3; }
    else z.re-=z.im>>3;
    return z;
}

template<uint32_t p>
pair lift(std::span<const uint32_t> src,size_t i,u64x4& state,typename quadratic<modint<p>>::lattice const& basis) {
    if (i>=src.size()) return {lanes{},lanes{}};
    auto z=linear_lift_eight<p,false>(src,i,state,basis);
    auto join=[](vftype x,vftype y) {
        auto a=__builtin_convertvector(x,i32x4),b=__builtin_convertvector(y,i32x4);
        return __builtin_shufflevector(a,b,0,1,2,3,4,5,6,7);
    };
    return {join(real(z[0]),real(z[1])),join(imag(z[0]),imag(z[1]))};
}

template<int hi> vftype as_double(lanes x) {
    if constexpr (hi) return __builtin_convertvector(__builtin_shufflevector(x,x,4,5,6,7),vftype);
    else return __builtin_convertvector(__builtin_shufflevector(x,x,0,1,2,3),vftype);
}
template<uint32_t p,int phase,int hi> vpoint fold(pair u,pair v) {
    constexpr double scale=p==998244353 ? 1. : std::sqrt(5.);
    if constexpr (phase==0) return {as_double<hi>(u.re+v.re),as_double<hi>(u.im+v.im)*scale};
    else if constexpr (phase==4) return {as_double<hi>(u.re-v.re),as_double<hi>(u.im-v.im)*scale};
    else if constexpr (p==998244353) {
        if constexpr (phase==2) return {as_double<hi>(u.re-v.im),as_double<hi>(u.im+v.re)};
        else return {as_double<hi>(u.re+v.im),as_double<hi>(u.im-v.re)};
    } else {
        constexpr double sign=phase==2 ? 1. : -1.;
        return {as_double<hi>(u.re)-(sign*scale)*as_double<hi>(v.im),
                scale*as_double<hi>(u.im)+sign*as_double<hi>(v.re)};
    }
}

template<uint32_t p,int phase>
void store_fold(spectrum_vector& dest,size_t i,pair u,pair v) {
    dest[i/flen]=fold<p,phase,0>(u,v);
    dest[i/flen+1]=fold<p,phase,1>(u,v);
}

// Both parsed word arrays are consumed. The upper half of a holds the two
// field values while its lower half still holds the packed input digits.
template<uint32_t p> void multiply(auto& a,auto& b,size_t n) {
    using Q=quadratic<modint<p>>;
    using A=arithmetic<p>;
    Q::init();
    const typename Q::lattice basis;
    size_t h=n/4,as=a.size(),bs=b.size(),need=as+bs-1;
    a.resize(n); b.resize(2*h);
    auto sa=Q::seed(), ta=jump_half(sa,h/8), sb=Q::seed(),tb=jump_half(sb,h/8);
    spectrum_vector x(h/flen),y(h/flen);
    auto first=[&](auto& input,size_t size,size_t i,u64x4& lo,u64x4& hi,spectrum_vector& dest) {
        auto view=std::span<const uint32_t>(input.data(),size);
        auto u=lift<p>(view,i,lo,basis),v=lift<p>(view,h+i,hi,basis);
        save(input,i,encode<p>(u)); save(input,h+i,encode<p>(v));
        store_fold<p,0>(dest,i,u,v);
    };
    for (size_t i=0;i<h;i+=8) {
        first(a,as,i,sa,ta,x); first(b,bs,i,sb,tb,y);
    }
    auto next=[&]<int phase>(size_t i) {
        store_fold<p,phase>(x,i,decode<p>(load(a,i)),decode<p>(load(a,h+i)));
        store_fold<p,phase>(y,i,decode<p>(load(b,i)),decode<p>(load(b,h+i)));
    };
    auto project=[&](auto value,size_t j) {
        auto u=Q::template project<p==998244353>(value(j),false,basis);
        auto v=Q::template project<p==998244353>(value(j+1),false,basis);
        return __builtin_shufflevector(u,v,0,1,2,3,4,5,6,7);
    };
    const vftype scale=vz+double(flen)/h,half_scale=scale*0.5;
    auto plain=[&](size_t k){return x[k]*scale;};
    multiply_quarter<0>(x,y);
    for (size_t i=0;i<h;i+=8) {
        save(a,3*h+i,project(plain,i/flen));
        next.template operator()<4>(i);
    }
    multiply_quarter<4>(x,y);
    for (size_t i=0;i<h;i+=8) {
        auto plus=load(a,3*h+i),minus=project(plain,i/flen);
        save(a,2*h+i,A::half(A::add(plus,minus)));
        save(a,3*h+i,A::half(A::sub(plus,minus)));
        next.template operator()<2>(i);
    }
    multiply_quarter<2>(x,y);
    spectrum_vector saved;
    if constexpr (p==998244353) {
        for (size_t i=0;i<h;i+=8) {
            auto at_i=project(plain,i/flen);
            next.template operator()<6>(i);
            save(b,i,at_i);
        }
    } else {
        x.swap(saved);
        x.resize(h/flen);
        for (size_t i=0;i<h;i+=8) next.template operator()<6>(i);
    }
    multiply_quarter<6>(x,y);
    for (size_t i=0;i<h;i+=8) {
        auto e=load(a,2*h+i),o=load(a,3*h+i);
        u32x8 s,t;
        if constexpr (p==998244353) {
            auto positive=load(b,i),negative=project(plain,i/flen);
            s=A::half(A::add(positive,negative));
            constexpr uint32_t inv2i=(uint64_t(p-911660635)*((p+1)/2))%p;
            t=A::mul(A::sub(positive,negative),inv2i);
        } else {
            s=project([&](size_t j){return (saved[j]+x[j])*half_scale;},i/flen);
            t=project([&](size_t j){return vi(x[j]-saved[j])*half_scale;},i/flen);
        }
        auto c0=A::half(A::add(e,s)),c1=A::half(A::add(o,t));
        save(a,i,c0); save(a,h+i,c1); save(a,2*h+i,A::sub(e,c0)); save(a,3*h+i,A::sub(o,c1));
    }
    a.resize(need);
}
}
