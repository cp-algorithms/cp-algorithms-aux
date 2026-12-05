template<int operand>
void fill_split(auto const& a,phasevector<2>& real_fft,phasevector<8>& plus,phasevector<9>& minus,
                weights const& rw,weights const& cw) {
    const size_t n=a.size(),h=n/2;
    real_fft.r.resize(h/flen);plus.r.resize(h/flen);minus.r.resize(h/flen);
    const vpoint s{vz+sr,vz+si};
    for(size_t i=0;i<h;i+=flen) {
        u32x4 lo,hi;
        std::memcpy(&lo,a.data()+i,sizeof(lo)); std::memcpy(&hi,a.data()+h+i,sizeof(hi));
        auto [u,z]=lift<operand>(lo);auto [v,w]=lift<operand>(hi);
        real_fft.at(i)={u*rw.at(i),v*rw.at(h+i)};
        auto scale=cw.at(i);w=w*s;
        plus.at(i)=(z+w)*scale;minus.at(i)=(z-w)*scale;
    }
}
template<class Words> bool multiply(Words& a,Words const& b) {
    size_t n=a.size(),h=n/2;
    if(n!=b.size() || n<8192 || n>(1u<<19) || !std::has_single_bit(n)) return false;
    phasevector<2> l(0),m(0);phasevector<8> x(0),y(0);phasevector<9> z(0),w(0);
    weights rw(n,log_real),cw(n,log_complex);
    fill_split<0>(a,l,x,z,rw,cw);fill_split<1>(b,m,y,w,rw,cw);
    auto product=[](auto& a,auto& b) {a.forward();b.forward();a.multiply(b);};
    product(l,m);product(x,y);product(z,w);
    weights ir(n,-log_real),ic(n,-log_complex);
    Words answer(2*n);
    const vftype scale=vz+double(flen)/h;
    const vpoint invs{vz+isr,vz+isi};
    auto coordinates=[](vftype r,vpoint c) {
        std::array<vftype,3> raw;
        for(size_t j=0;j<3;++j) raw[j]=r*interp[j][0]+real(c)*interp[j][1]+imag(c)*interp[j][2];
        RETURN_DIGITS
    };
    for(size_t i=0;i<h;i+=8) {
        std::array<std::array<u32x4,3>,2> low,high;
        for(size_t lane=0;lane<2;++lane) {
            size_t k=i+lane*flen;
            auto f=l.at(k),u=x.at(k),v=z.at(k);auto weight=ic.at(k)*(scale*.5);
            low[lane]=coordinates(real(f)*(ir.at(k)*scale),(u+v)*weight);
            high[lane]=coordinates(imag(f)*(ir.at(h+k)*scale),((u-v)*weight)*invs);
        }
        auto save_pair=[&](size_t k,auto const& values) {
            std::array<u32x8,3> joined;
            for(size_t j=0;j<3;++j) joined[j]=__builtin_shufflevector(values[0][j],values[1][j],0,1,2,3,4,5,6,7);
            save(answer,k,project_three<0>(joined));save(answer,n+k,project_three<1>(joined));
        };
        save_pair(i,low);save_pair(h+i,high);
    }
    answer.resize(2*n-1);
    CUBIC_CHECK
    a.swap(answer);return true;
}
