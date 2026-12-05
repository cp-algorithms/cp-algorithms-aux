namespace gaussian_eight {
using namespace packed_fft;
constexpr uint32_t p=998244353,root=911660635;
using Q=quadratic<modint<p>>;
using F=arithmetic<p>;
GAUSSIAN_WEIGHT_TABLE

template<int k> pair turn(pair u) {
    if constexpr(k%4==0) return u;
    if constexpr(k%4==1) return {-u.im,u.re};
    if constexpr(k%4==2) return {-u.re,-u.im};
    if constexpr(k%4==3) return {u.im,-u.re};
}
template<int phase> pair fold_at(std::array<pair,4> u) {
    // For odd phases the four powers of 1+i are 1, 1+i, 2i, -2+2i.
    if constexpr(phase%2) {
        auto [x,y]=u[1];u[1]={x-y,x+y};
        auto [v,w]=u[2];u[2]={-2*w,2*v};
        auto [s,t]=u[3];u[3]={-2*(s+t),2*(s-t)};
    }
    auto v=turn<phase/2>(u[1]),w=turn<phase/2*2>(u[2]),s=turn<phase/2*3>(u[3]);
    return {(u[0].re+w.re)+(v.re+s.re),(u[0].im+w.im)+(v.im+s.im)};
}
template<int phase> void fill(auto const& in,spectrum_vector& out,weights const& weight) {
    size_t h=out.size()*flen;
    for(size_t i=0;i<h;i+=8) {
        std::array<pair,4> v;
        for(size_t j=0;j<4;++j)v[j]=decode<p>(load(in,j*h+i));
        auto z=fold_at<phase>(v);
        auto put=[&]<int half>() {
            size_t k=i+half*flen;
            vpoint x{as_double<half>(z.re),as_double<half>(z.im)};
            if constexpr(phase%2)x=x*weight.at(k);
            out[k/flen]=x;
        };
        put.template operator()<0>();put.template operator()<1>();
    }
}
std::array<u32x8,4> inverse_four(auto const& answer,size_t offset,size_t h,size_t i) {
    auto x=load(answer,offset+i),y=load(answer,offset+h+i);
    auto z=load(answer,offset+2*h+i),w=load(answer,offset+3*h+i);
    auto e=F::add(x,z),f=F::add(y,w),o=F::sub(x,z),t=F::mul(F::sub(w,y),root);
    return {F::add(e,f),F::add(o,t),F::sub(e,f),F::sub(o,t)};
}
template<class Words> bool multiply(Words& a,Words const& b,size_t n) {
    const size_t h=n/8,need=a.size()+b.size()-1;
    if(h<256 || a.size()>4*h || b.size()>4*h)return false;
    Q::init();const Q::lattice basis;
    auto packed=[&](auto const& words) {
        Words out(4*h);
        auto state=Q::seed();
        auto src=std::span<const uint32_t>(words.data(),words.size());
        for(size_t i=0;i<4*h;i+=8)save(out,i,encode<p>(lift<p>(src,i,state,basis)));
        return out;
    };
    auto left=packed(a),right=packed(b);
    Words answer(n);
    spectrum_vector x(h/flen),y(h/flen);
    weights fw(h,std::log(2.)/2),bw(h,-std::log(2.)/2);
    const vftype scale=vz+double(flen)/h;
    auto branch=[&]<int phase>() {
        fill<phase>(left,x,fw);fill<phase>(right,y,fw);
        multiply_quarter<phase>(x,y);
        constexpr size_t slot=(phase%2)*4+phase/2;
        auto project=[&](size_t i) {
            auto f=scale;
            if constexpr(phase%2)f*=bw.at(i);
            return Q::project<true>(x[i/flen]*f,false,basis);
        };
        for(size_t i=0;i<h;i+=8) {
            auto l=project(i),u=project(i+flen);
            save(answer,slot*h+i,__builtin_shufflevector(l,u,0,1,2,3,4,5,6,7));
        }
    };
    [&]<size_t... j>(std::index_sequence<j...>){(branch.template operator()<j>(),...);}(std::make_index_sequence<8>());
    // The unit roots give C_j+C_(j+4), and the corner roots give C_j-4*C_(j+4).
    constexpr uint32_t inv4=(3ull*p+1)/4,inv5=(3ull*p+1)/5,ic=(2ull*p+1-root)/2;
    static_assert(5ull*inv5%p==1 && uint64_t(1+root)*ic%p==1);
    constexpr uint32_t ic2=uint64_t(ic)*ic%p,ic3=uint64_t(ic)*ic2%p;
    constexpr std::array<uint32_t,4> inverse_position{inv4,uint32_t(uint64_t(inv4)*ic%p),
        uint32_t(uint64_t(inv4)*ic2%p),uint32_t(uint64_t(inv4)*ic3%p)};
    for(size_t i=0;i<h;i+=8) {
        auto units=inverse_four(answer,0,h,i),corners=inverse_four(answer,4*h,h,i);
        for(size_t j=0;j<4;++j) {
            auto u=F::mul(units[j],inv4),v=F::mul(corners[j],inverse_position[j]);
            auto upper=F::mul(F::sub(u,v),inv5);
            save(answer,j*h+i,F::sub(u,upper));save(answer,(j+4)*h+i,upper);
        }
    }
    answer.resize(need);
    GAUSSIAN_VERIFY
    a.swap(answer);return true;
}
}
