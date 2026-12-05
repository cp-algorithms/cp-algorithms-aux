// Every right-hand representative vanishes at t=1 modulo 2. Products do
// too, including the upper half after it is multiplied by t.
std::array<u32x4,3> recover(std::array<vftype,3> const& raw) {
    std::array<vftype,3> z;
    u64x4 parity{};
    for(size_t j=0;j<3;++j) {
        z[j]=round(raw[j]);
        // Adding the bias exposes the integer units bit for ordinary
        // magnitudes. Larger coordinates use division by two directly.
        vftype bias=vz+0x1.8p52;
        auto units=u64x4(z[j]+bias)&1;
        auto wide=u64x4(abs(z[j])>=0x1p51);
        if(__builtin_ia32_movmskpd256(__m256d(wide))) {
            auto odd=u64x4(z[j]!=2.*round(z[j]*.5))&1;
            units=(units&~wide)|(odd&wide);
        }
        parity^=units;
    }
    if(__builtin_ia32_movmskpd256(__m256d(parity<<63))) {
        for(size_t lane=0;lane<flen;++lane) if(parity[lane]) {
            double d[3];for(int j=0;j<3;++j) d[j]=raw[j][lane]-z[j][lane];
            double best=std::numeric_limits<double>::infinity();
            std::array<int,3> correction{};
            for(int a=-1;a<=1;++a) for(int b=-1;b<=1;++b) for(int c=-1;c<=1;++c) if((a+b+c)%2) {
                auto x=d[0]-a,y=d[1]-b,t=d[2]-c;
                auto cost=x*(metric[0][0]*x+2*metric[0][1]*y+2*metric[0][2]*t)
                         +y*(metric[1][1]*y+2*metric[1][2]*t)+metric[2][2]*t*t;
                if(cost<best) {best=cost;correction={a,b,c};}
            }
            for(int j=0;j<3;++j) z[j][lane]+=correction[j];
        }
    }
    std::array<u32x4,3> out;
    for(size_t i=0;i<3;++i) {
        auto q=round(z[i]*(1./p));
        auto rem=vftype(_mm256_fnmadd_pd(__m256d(q),_mm256_set1_pd(p),__m256d(z[i])));
        auto v=i32x4(_mm256_cvttpd_epi32(__m256d(rem)));
        out[i]=u32x4(v)+(u32x4(v<0)&p);
    }
    return out;
}
