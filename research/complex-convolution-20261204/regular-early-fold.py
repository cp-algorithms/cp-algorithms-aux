"""998244353 release: (1) fold both operands for the check right after padding, while they are cached;
(2) non-temporal stores for the three a-side spectra in the first fill."""
from prepare import work, store
from quarters import once

base = (work / "regular-half-cubic-padded-short.cpp").read_text()

def early(s):
    # The points are drawn before the product is computed. The cubic path draws no other
    # randomness and never reads the points, so the computed answer is independent of them.
    s = once(s, "bool certified(auto const& a,auto const& b,auto const& c) {", """struct prepared_folds {
    std::array<uint32_t,4> points;
    std::array<remainder,4> x,y;
    size_t as=0,bs=0;
    bool ready=false;
};
inline prepared_folds prepared;
// Draw the points and fold both operands now; certify_prepared checks the product later.
inline void prepare(auto const& a,auto const& b) {
    prepared.ready=false;
    std::array<uint64_t,4> words;
    if(::getentropy(words.data(),sizeof(words))!=0) return;
    for(size_t i=0;i<4;++i) prepared.points[i]=1+words[i]%(prime-1);
    prepared.x=fold_four(a,prepared.points);prepared.y=fold_four(b,prepared.points);
    prepared.as=a.size();prepared.bs=b.size();prepared.ready=true;
}
inline bool certify_prepared(auto const& c) {
    auto& f=prepared;
    if(!f.ready || c.size()!=f.as+f.bs-1) return false;
    f.ready=false;
    auto z=fold_four(c,f.points);
    for(size_t i=0;i<4;++i) if(!agrees(f.x[i],f.y[i],z[i],f.points[i])) return false;
    return true;
}
bool certified(auto const& a,auto const& b,auto const& c) {""")
    s = once(s, "    if(!product_check::certified(a,b,answer)) return false;\n",
             "    if(!product_check::certify_prepared(answer)) return false;\n")
    s = once(s, "        if (cubic_fft::multiply(a,b,kept,result)) {",
             "        // Only where cubic_fft::multiply goes on to its check.\n        if (a.size()==b.size() && a.size()>=8192 && a.size()<=(1u<<19) && std::has_single_bit(a.size())) product_check::prepare(a,b);\n        if (cubic_fft::multiply(a,b,kept,result)) {")
    return s

def stream(s):
    s = once(s, """        l.at(i)={r*weight_real,t*weight_real};
        auto weight=cw.at(i);
        x.at(i)=(u+v)*weight;z.at(i)=(u-v)*weight;
    }
""", """        auto put=[](auto& out,size_t j,vpoint value) {
            auto* d=reinterpret_cast<double*>(out.r.data()+j/flen);
            _mm256_stream_pd(d,__m256d(real(value)));_mm256_stream_pd(d+4,__m256d(imag(value)));
        };
        put(l,i,{r*weight_real,t*weight_real});
        auto weight=cw.at(i);
        put(x,i,(u+v)*weight);put(z,i,(u-v)*weight);
    }
    _mm_sfence();
""")
    return s

store("regular-early-fold-cubic-padded-short", early(base))
store("regular-stream-fill-cubic-padded-short", stream(base))
store("regular-early-stream-cubic-padded-short", stream(early(base)))
