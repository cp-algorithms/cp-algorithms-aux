"""Run all three cubic products in the existing complex FFT modulo X^h-i."""
from prepare import here,work,store
from quarters import once

weights="""struct complex_weights {
    static constexpr size_t block=256;
    alignas(32) std::array<double,block> re,im;
    std::vector<point> coarse;
    complex_weights(size_t n,double log_radius,double angle):coarse(n/block) {
        auto power=[&](size_t j) {
            return polar<double>(std::exp(log_radius*j/n),angle*j/n);
        };
        for(size_t j=0;j<block;++j){auto z=power(j);re[j]=real(z);im[j]=imag(z);}
        for(size_t j=0;j<coarse.size();++j)coarse[j]=power(j*block);
    }
    vpoint at(size_t j) const {
        vpoint local{vftype(_mm256_load_pd(re.data()+j%block)),vftype(_mm256_load_pd(im.data()+j%block))};
        auto c=coarse[j/block];
        return local*vpoint{vz+real(c),vz+imag(c)};
    }
};
"""
for base in ("billion-packed-cubic","billion-packed-one-pass"):
    s=(work/(base+".cpp")).read_text()
    a=s.index("template<class Words> bool multiply",s.index("namespace cubic_fft {"))
    head,body=s[:a],s[a:]
    body=once(body,"phasevector<2> l(0),m(0);","cvector l(0),m(0);")
    body=once(body,"phasevector<8> x(0),y(0);","cvector x(0),y(0);")
    body=once(body,"phasevector<9> z(0),w(0);","cvector z(0),w(0);")
    body=once(body,"weights rw(n,log_real),cw(n,log_complex);","""weights rw(n,log_real);
    // The two wraps are s and -s. A common coefficient twist changes their
    // unit phases to i and -i. Conjugate the second one to use the same FFT.
    constexpr double angle=2*std::atan2(si,sr)-std::numbers::pi;
    complex_weights cw(n,log_complex,angle);""")
    body=once(body,"weights ir(n,-log_real),ic(n,-log_complex);",
              "weights ir(n,-log_real);\n    complex_weights ic(n,-log_complex,-angle);")
    body=once(body,"=(u-v)*scale;","=conj((u-v)*scale);")
    body=once(body,"auto f=l.at(k),u=x.at(k),v=z.at(k);",
              "auto f=l.at(k),u=x.at(k),v=conj(z.at(k));")
    s=head+weights+body
    store(base+"-unit-phase",s)
    a=s.index("namespace cubic_fft {")
    store(base+"-unit-phase-raw",s[:a]+once(s[a:],"    if(!product_check::certified(a,b,answer)) return false;",""))
