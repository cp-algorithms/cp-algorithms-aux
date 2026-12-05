using tile=std::array<std::array<vpoint,2>,4>;
template<int phase,bool inverse> tile outer(tile v) {
    const point w=phasevector<phase>::roots[5];
    auto rotate=[](vpoint a,point root) {
        if constexpr(phase==0) return a;
        return a*vpoint{vz+real(root),inverse?vz-imag(root):vz+imag(root)};
    };
    const point w2=w*w,w3=w2*w;
    for(int j=0;j<2;++j) {
        auto A=v[0][j],B=v[1][j],C=v[2][j],D=v[3][j];
        if constexpr(inverse) {
            auto s=A+B,t=C+D,u=A-B,z=vi(C-D);
            v[0][j]=s+t;v[1][j]=rotate(u-z,w);v[2][j]=rotate(s-t,w2);v[3][j]=rotate(u+z,w3);
        } else {
            B=rotate(B,w);C=rotate(C,w2);D=rotate(D,w3);
            auto s=A+C,t=B+D,u=A-C,z=vi(B-D);
            v[0][j]=s+t;v[1][j]=s-t;v[2][j]=u+z;v[3][j]=u-z;
        }
    }
    return v;
}
template<int phase> void put(spectrum_vector& x,size_t i,size_t g,tile v) {
    auto data=outer<phase,false>(v);
    for (size_t q=0;q<4;++q) for (size_t j=0;j<2;++j) x[(i+q*g)/flen+j]=data[q][j];
}
template<int phase> tile take(spectrum_vector const& x,size_t i,size_t g) {
    tile v;
    for (size_t q=0;q<4;++q) for (size_t j=0;j<2;++j) v[q][j]=x[(i+q*g)/flen+j];
    return outer<phase,true>(v);
}
template<int phase> void inside(spectrum_vector& x,spectrum_vector& y) {
    phasevector<phase> a(0),b(0);a.r.swap(x);b.r.swap(y);
    a.middle_children(b);a.r.swap(x);b.r.swap(y);
}
template<uint32_t p> void fused(auto& a,auto& b,size_t n) {
    using Q=quadratic<modint<p>>;
    using A=arithmetic<p>;
    Q::init();const typename Q::lattice basis;
    size_t as=a.size(),bs=b.size(),need=as+bs-1,h=n/4,g=h/4;
    assert(g>=1024 && std::has_single_bit(g) && !(std::countr_zero(g)&1));
    a.resize(n); b.resize(2*h);
    spectrum_vector x(h/flen),y(h/flen),held;
    auto first=[&](auto& input,size_t size,spectrum_vector& out) {
        auto view=std::span<const uint32_t>(input.data(),size);
        std::array<u64x4,8> state;state[0]=Q::seed();
        for(size_t q=1;q<8;++q)state[q]=jump_half(state[q-1],g/8);
        for(size_t i=0;i<g;i+=8) {
            tile z;
            for(size_t q=0;q<4;++q) {
                size_t k=i+q*g;
                auto u=lift<p>(view,k,state[q],basis),v=lift<p>(view,h+k,state[q+4],basis);
                save(input,k,encode<p>(u));save(input,h+k,encode<p>(v));
                z[q]={fold<p,0,0>(u,v),fold<p,0,1>(u,v)};
            }
            put<0>(out,i,g,z);
        }
    };
    first(a,as,x);first(b,bs,y);
    auto refill=[&]<int phase>(auto& input,spectrum_vector& out,size_t i) {
        tile z;
        for(size_t q=0;q<4;++q) {
            size_t k=i+q*g;
            auto u=decode<p>(load(input,k)),v=decode<p>(load(input,h+k));
            z[q]={fold<p,phase,0>(u,v),fold<p,phase,1>(u,v)};
        }
        put<phase>(out,i,g,z);
    };
    auto residues=[&](vpoint u,vpoint v) {
        auto lo=Q::template project<(p==998244353)>(u,false,basis),hi=Q::template project<(p==998244353)>(v,false,basis);
        return __builtin_shufflevector(lo,hi,0,1,2,3,4,5,6,7);
    };
    const vftype scale=vz+double(flen)/h,half_scale=scale*.5;
    inside<0>(x,y);
    for(size_t i=0;i<g;i+=8) {
        auto z=take<0>(x,i,g);
        for(size_t q=0;q<4;++q) save(a,3*h+i+q*g,residues(z[q][0]*scale,z[q][1]*scale));
        refill.template operator()<4>(a,x,i);refill.template operator()<4>(b,y,i);
    }
    inside<4>(x,y);
    for(size_t i=0;i<g;i+=8) {
        auto z=take<4>(x,i,g);
        for(size_t q=0;q<4;++q) {
            size_t k=i+q*g;
            auto u=load(a,3*h+k),v=residues(z[q][0]*scale,z[q][1]*scale);
            save(a,2*h+k,A::half(A::add(u,v)));save(a,3*h+k,A::half(A::sub(u,v)));
        }
        refill.template operator()<2>(a,x,i);refill.template operator()<2>(b,y,i);
    }
    inside<2>(x,y);
    if constexpr (p!=998244353) {x.swap(held);x.resize(h/flen);}
    for(size_t i=0;i<g;i+=8) {
        tile positive;
        if constexpr (p==998244353) positive=take<2>(x,i,g);
        refill.template operator()<6>(a,x,i);refill.template operator()<6>(b,y,i);
        if constexpr (p==998244353) for(size_t q=0;q<4;++q)
            save(b,i+q*g,residues(positive[q][0]*scale,positive[q][1]*scale));
    }
    inside<6>(x,y);
    for(size_t i=0;i<g;i+=8) {
        auto t=take<6>(x,i,g);
        tile s;
        if constexpr (p!=998244353) s=take<2>(held,i,g);
        for(size_t q=0;q<4;++q) {
            size_t k=i+q*g;
            auto e=load(a,2*h+k),o=load(a,3*h+k);
            u32x8 plus,minus;
            if constexpr(p==998244353) {
                auto pos=load(b,k),neg=residues(t[q][0]*scale,t[q][1]*scale);
                plus=A::half(A::add(pos,neg));
                constexpr uint32_t inv2i=uint64_t(p-911660635)*((p+1)/2)%p;
                minus=A::mul(A::sub(pos,neg),inv2i);
            } else {
                plus=residues((s[q][0]+t[q][0])*half_scale,(s[q][1]+t[q][1])*half_scale);
                minus=residues(vi(t[q][0]-s[q][0])*half_scale,vi(t[q][1]-s[q][1])*half_scale);
            }
            auto c0=A::half(A::add(e,plus)),c1=A::half(A::add(o,minus));
            save(a,k,c0);save(a,h+k,c1);save(a,2*h+k,A::sub(e,c0));save(a,3*h+k,A::sub(o,c1));
        }
    }
    a.resize(need);
}
