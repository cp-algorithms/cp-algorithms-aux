namespace real_cubic {
using namespace shallow;
constexpr uint32_t p=FIELD_PRIME;
using F=arithmetic<p>;
CUBIC_CONSTANTS
WEIGHT_TABLE
PROJECT_THREE

template<int operand> void fill(auto const& a,std::array<phasevector<2>,3>& spectra,
                               std::array<weights,3> const& w) {
    size_t h=a.size()/2;
    for(auto& fft:spectra)fft.r.resize(h/flen);
    auto lift=[](u32x4 v) {
        auto x=__builtin_convertvector(i32x4(v),vftype);
        auto coordinate=[&](double k){return x*k-round(x*(k/p))*p;};
        return std::array{coordinate(quotients[operand][0]),coordinate(quotients[operand][1])};
    };
    for(size_t i=0;i<h;i+=flen) {
        u32x4 a0,a1;std::memcpy(&a0,a.data()+i,sizeof(a0));std::memcpy(&a1,a.data()+h+i,sizeof(a1));
        auto l=lift(a0),u=lift(a1);
        for(size_t k=0;k<3;++k) {
            double ex=embed[operand][0][k],ey=embed[operand][1][k];
            vpoint z{l[0]*ex+l[1]*ey,(u[0]*ex+u[1]*ey)*upper_scale[k]};
            spectra[k].at(i)=z*w[k].at(i);
        }
    }
}

template<class Words> bool multiply(Words& a,Words const& b) {
    const size_t n=a.size(),h=n/2;
    if(n!=b.size() || n<8192 || n>(1u<<19) || !std::has_single_bit(n))return false;
    using fft=phasevector<2>;
    std::array<fft,3> x{fft(0),fft(0),fft(0)},y{fft(0),fft(0),fft(0)};
    auto weights_for=[&](int direction){
        return std::array{weights(n,direction*logs[0]),weights(n,direction*logs[1]),weights(n,direction*logs[2])};
    };
    auto fw=weights_for(1);
    fill<0>(a,x,fw);fill<1>(b,y,fw);
    for(size_t k=0;k<3;++k){x[k].forward();y[k].forward();x[k].multiply(y[k]);}
    auto bw=weights_for(-1);
    Words answer(2*n);
    for(size_t i=0;i<h;i+=8) {
        std::array<std::array<u32x4,3>,2> low,high;
        for(size_t side=0;side<2;++side) {
            size_t j=i+side*flen;
            std::array<vpoint,3> v;
            for(size_t k=0;k<3;++k)v[k]=x[k].at(j)*(bw[k].at(j)*(double(flen)/h));
            for(size_t c=0;c<3;++c) {
                low[side][c]=centered::residue(real(v[0])*interp[c][0]+real(v[1])*interp[c][1]+real(v[2])*interp[c][2]);
                high[side][c]=centered::residue(imag(v[0])*upper_interp[c][0]+imag(v[1])*upper_interp[c][1]+imag(v[2])*upper_interp[c][2]);
            }
        }
        auto put=[&](size_t j,auto const& halves) {
            std::array<u32x8,3> z;
            for(size_t k=0;k<3;++k)z[k]=__builtin_shufflevector(halves[0][k],halves[1][k],0,1,2,3,4,5,6,7);
            save(answer,j,project_three<0>(z));save(answer,n+j,project_three<1>(z));
        };
        put(i,low);put(h+i,high);
    }
    answer.resize(2*n-1);
    VERIFY_PRODUCT
    a.swap(answer);return true;
}
}
