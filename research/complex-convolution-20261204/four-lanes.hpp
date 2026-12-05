namespace four_lanes {
using namespace shallow;

// Lane order is evaluation at +1, -1, +i, -i as roots of (X^h)^4-1.
// Before the last four-coefficient products each lane has its own twiddle.
struct rotations {
    std::array<vpoint,32> base{};
    explicit rotations(size_t h) {
        for(size_t len=h;len>=16;len/=4) {
            size_t j=std::countr_zero(len),index=std::countr_zero(h)+5-j;
            std::array<point,4> w{phasevector<0>::roots[index],phasevector<4>::roots[index],
                                  phasevector<2>::roots[index],phasevector<6>::roots[index]};
            for(size_t l=0;l<4;++l) {real(base[j])[l]=real(w[l]);imag(base[j])[l]=imag(w[l]);}
        }
    }
    vpoint at(size_t lg,size_t k) const {
        auto e=phasevector<0>::eval_point(4*k);
        return base[lg]*vpoint{vz+real(e),vz+imag(e)};
    }
};

LEAF_IMPLEMENTATION

inline void subtree(vpoint* a,vpoint* b,size_t off,size_t len,rotations const& table) {
    if(len==16) {leaf(a+off,b+off,table.at(4,off/16));return;}
    const size_t q=len/4;
    auto v1=table.at(std::countr_zero(len),off/len),v2=v1*v1,v3=v1*v2;
    auto forward=[&](vpoint* x) {
        for(size_t i=off;i<off+q;++i) {
            auto A=x[i],B=x[i+q]*v1,C=x[i+2*q]*v2,D=x[i+3*q]*v3;
            auto t=A+C,u=B+D,z=A-C,w=vi(B-D);
            x[i]=t+u;x[i+q]=t-u;x[i+2*q]=z+w;x[i+3*q]=z-w;
        }
    };
    forward(a);forward(b);
    for(size_t k=0;k<4;++k)subtree(a,b,off+k*q,q,table);
    imag(v1)=-imag(v1);imag(v2)=-imag(v2);imag(v3)=-imag(v3);
    for(size_t i=off;i<off+q;++i) {
        auto A=a[i],B=a[i+q],C=a[i+2*q],D=a[i+3*q];
        auto t=A+B,u=C+D,z=A-B,w=vi(C-D);
        a[i]=t+u;a[i+q]=(z-w)*v1;a[i+2*q]=(t-u)*v2;a[i+3*q]=(z+w)*v3;
    }
}

template<uint32_t p> void multiply(auto& a,auto const& b,size_t n) {
    using Q=quadratic<modint<p>>;
    Q::init();
    typename Q::lattice basis;
    size_t h=n/4,need=a.size()+b.size()-1;
    auto fill=[&](auto const& src) {
        spectrum_vector out(h);
        auto low=Q::seed(),high=jump_half(low,h/8);
        for(size_t i=0;i<h;i+=8) {
            auto u=linear_lift_eight<p,p!=998244353>(src,i,low,basis);
            auto v=linear_lift_eight<p,p!=998244353>(src,h+i,high,basis);
            for(size_t j=0;j<2;++j) {
                auto iv=vi(v[j]);
                auto lanes=phasevector<0>::transpose({u[j]+v[j],u[j]-v[j],u[j]+iv,u[j]-iv});
                std::copy(lanes.begin(),lanes.end(),out.begin()+i+4*j);
            }
        }
        return out;
    };
    auto x=fill(a),y=fill(b);
    rotations table(h);
    subtree(x.data(),y.data(),0,h,table);
    a.resize(n);
    const auto scale=vz+1./h;
    for(size_t i=0;i<h;i+=4) {
        auto z=phasevector<0>::transpose({x[i],x[i+1],x[i+2],x[i+3]});
        auto even=z[0]+z[1],odd=z[0]-z[1],s=z[2]+z[3],t=vi(z[2]-z[3]);
        std::array<vpoint,4> bands{even+s,odd-t,even-s,odd+t};
        for(size_t k=0;k<4;++k) {
            auto v=Q::template project<p==998244353>(bands[k]*scale,false,basis);
            std::memcpy(a.data()+k*h+i,&v,sizeof(v));
        }
    }
    a.resize(need);
}
}
