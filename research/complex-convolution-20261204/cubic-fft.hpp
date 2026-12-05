namespace cubic_fft {
using namespace shallow;
using F=arithmetic<1000000007>;
constexpr uint32_t p=1000000007;
CUBIC_CONSTANTS

struct weights {
    static constexpr size_t block=256;
    alignas(32) std::array<double,block> fine;
    std::vector<double> coarse;
    weights(size_t n,double log_magnitude):coarse(n/block) {
        for (size_t i=0;i<block;++i) fine[i]=std::exp(log_magnitude*double(i)/n);
        for (size_t i=0;i<coarse.size();++i) coarse[i]=std::exp(log_magnitude*(block*double(i))/n);
    }
    vftype at(size_t i) const {
        return vftype(_mm256_load_pd(fine.data()+i%block))*coarse[i/block];
    }
};
template<int operand>
std::pair<vftype,vpoint> lift(u32x4 words) {
    auto x=__builtin_convertvector(i32x4(words),vftype);
    auto r=[&](double k) {
        auto q=round(x*(k/double(p)));
        return x*k-q*p;
    };
    auto a=r(quotients[operand][0]),b=r(quotients[operand][1]);
    auto lane=[&](int i){return a*embed[operand][0][i]+b*embed[operand][1][i];};
    return {lane(0),{lane(1),lane(2)}};
}
template<int operand>
void fill(auto const& a,phasevector<2>& real_fft,phasevector<7>& complex_fft,
          weights const& real_weights,weights const& complex_weights) {
    size_t n=a.size(),half=n/2;
    real_fft.r.resize(half/flen);complex_fft.r.resize(n/flen);
    for(size_t i=0;i<half;i+=flen) {
        u32x4 lo,hi;
        std::memcpy(&lo,a.data()+i,sizeof(lo));std::memcpy(&hi,a.data()+half+i,sizeof(hi));
        auto [rl,cl]=lift<operand>(lo);auto [rh,ch]=lift<operand>(hi);
        real_fft.at(i)={rl*real_weights.at(i),rh*real_weights.at(half+i)};
        complex_fft.at(i)=cl*complex_weights.at(i);
        complex_fft.at(half+i)=ch*complex_weights.at(half+i);
    }
}
template<class Words> bool multiply(Words& a,Words const& b) {
    size_t n=a.size(),half=n/2;
    if (n!=b.size() || n<8192 || n>(1u<<19) || !std::has_single_bit(n)) return false;
    phasevector<2> l(0),m(0);phasevector<7> x(0),y(0);
    weights wr(n,log_real),wc(n,log_complex);
    fill<0>(a,l,x,wr,wc);fill<1>(b,m,y,wr,wc);
    l.forward();m.forward();l.multiply(m);
    x.forward();y.forward();x.multiply(y);
    weights ir(n,-log_real),ic(n,-log_complex);
    Words answer(2*n);
    const vftype rs=vz+double(flen)/half,cs=vz+double(flen)/n;
    for(size_t i=0;i<n;i+=8) {
        std::array<u32x8,3> z;
        auto coordinates=[&](size_t k) {
            auto pair=l.at(k%half);
            auto r=(k<half?real(pair):imag(pair))*(rs*ir.at(k));
            auto c=x.at(k)*(cs*ic.at(k));
            std::array<u32x4,3> v;
            for(size_t j=0;j<3;++j) {
                auto scalar=r*interp[j][0]+real(c)*interp[j][1]+imag(c)*interp[j][2];
                v[j]=centered::residue(scalar);
            }
            return v;
        };
        auto u=coordinates(i),v=coordinates(i+flen);
        for(size_t j=0;j<3;++j) z[j]=__builtin_shufflevector(u[j],v[j],0,1,2,3,4,5,6,7);
        for(size_t j=0;j<2;++j) {
            auto out=F::add(F::add(F::mul(z[0],projection[j][0]),F::mul(z[1],projection[j][1])),F::mul(z[2],projection[j][2]));
            save(answer,j*n+i,out);
        }
    }
    answer.resize(2*n-1);
    CUBIC_CHECK
    a.swap(answer); return true;
}
}
