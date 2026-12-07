"""998244353 cubic release: the product check folds a and b inside their first lift loops and the answer
right after the interpolation stores it, so no separate passes remain. Two weight families:
four scalar points in F_p (the released bound) or one point s in F_(p^2) = F_p[t]/(t^2-3) (half the work,
weaker bound). A third variant keeps the separate passes but uses the F_(p^2) point (attribution only)."""
from prepare import work, store
from quarters import once

base = (work / "regular-half-cubic-padded-short.cpp").read_text()

folds = r"""
// Remainders modulo x^64 - s, folded from 4 consecutive words at a time. Several streams may feed the
// same buckets: each stream carries its own row weight. Q lanes: four scalar points, or the two
// coordinates of one point of F_(p^2).
template<int Q> struct stream_fold {
    using wide=simd<uint64_t,4>;
    wide acc[Q][16]{},lo[Q][16]{},hi[Q][16]{};
    [[gnu::always_inline]] void add(size_t i,u32x4 words,const uint32_t* w) {
        auto ext=_mm256_cvtepu32_epi64(__m128i(words));
        size_t v=i%block/4;
        for(int q=0;q<Q;++q) acc[q][v]+=wide(_mm256_mul_epu32(ext,_mm256_set1_epi32(w[q])));
    }
    void flush() {
        for(int q=0;q<Q;++q)for(size_t v=0;v<16;++v) {lo[q][v]+=acc[q][v]&UINT32_MAX;hi[q][v]+=acc[q][v]>>32;acc[q][v]=wide{};}
    }
    std::array<remainder,Q> finish() {
        flush();
        std::array<remainder,Q> r;
        for(int q=0;q<Q;++q)for(size_t j=0;j<block;++j)
            r[q][j]=((static_cast<unsigned __int128>(hi[q][j/4][j%4])<<32)+lo[q][j/4][j%4])%prime;
        return r;
    }
};
inline uint32_t mul_mod(uint64_t x,uint64_t y){return uint32_t(x*y%prime);}
inline uint32_t pow_mod(uint64_t x,uint64_t e){uint64_t y=1;for(;e;e>>=1,x=x*x%prime)if(e&1)y=y*x%prime;return uint32_t(y);}
// Four independent points of F_p: the released check.
struct scalar_points {
    static constexpr int Q=4;
    std::array<uint32_t,4> pt;
    bool draw() {
        std::array<uint64_t,4> words;
        if(::getentropy(words.data(),sizeof(words))!=0) return false;
        for(size_t i=0;i<4;++i) pt[i]=1+words[i]%(prime-1);
        return true;
    }
    void power(uint32_t* w,uint64_t e) const {for(int q=0;q<4;++q)w[q]=pow_mod(pt[q],e);}
    void step(uint32_t* w) const {for(int q=0;q<4;++q)w[q]=mul_mod(w[q],pt[q]);}
    bool agree(std::array<remainder,4> const& x,std::array<remainder,4> const& y,std::array<remainder,4> const& z) const {
        for(int q=0;q<4;++q) if(!agrees(x[q],y[q],z[q],pt[q])) return false;
        return true;
    }
};
// One point s of F_(p^2) = F_p[t]/(t^2-3); 3 is not a square modulo 998244353. Distinct s give coprime
// x^64 - s, so at most deg(error)/64 < 2^14 of the p^2 values of s hide a given wrong answer.
struct extension_point {
    static constexpr int Q=2;
    static constexpr uint64_t g=3;
    uint32_t s0,s1;
    static std::array<uint32_t,2> times(std::array<uint32_t,2> x,std::array<uint32_t,2> y) {
        return {uint32_t((uint64_t(x[0])*y[0]+g*(uint64_t(x[1])*y[1]%prime))%prime),
                uint32_t((uint64_t(x[0])*y[1]+uint64_t(x[1])*y[0])%prime)};
    }
    bool draw() {
        std::array<uint64_t,2> words;
        if(::getentropy(words.data(),sizeof(words))!=0) return false;
        constexpr uint64_t limit=UINT64_MAX-UINT64_MAX%prime;
        if(words[0]>=limit || words[1]>=limit) return false;
        s0=uint32_t(words[0]%prime);s1=uint32_t(words[1]%prime);
        return true;
    }
    void power(uint32_t* w,uint64_t e) const {
        std::array<uint32_t,2> y{1,0},x{s0,s1};
        for(;e;e>>=1,x=times(x,x)) if(e&1) y=times(y,x);
        w[0]=y[0];w[1]=y[1];
    }
    void step(uint32_t* w) const {auto y=times({w[0],w[1]},{s0,s1});w[0]=y[0];w[1]=y[1];}
    bool agree(std::array<remainder,2> const& x,std::array<remainder,2> const& y,std::array<remainder,2> const& z) const {
        // Each term is below 4p^2 < 2^62; 64 terms fit unsigned __int128.
        std::array<unsigned __int128,2*block> even{},odd{};
        for(size_t i=0;i<block;++i)for(size_t j=0;j<block;++j) {
            even[i+j]+=uint64_t(x[0][i])*y[0][j]+g*(uint64_t(x[1][i])*y[1][j]);
            odd[i+j]+=uint64_t(x[0][i])*y[1][j]+uint64_t(x[1][i])*y[0][j];
        }
        auto at=[&](size_t k){return std::array<uint32_t,2>{uint32_t(even[k]%prime),uint32_t(odd[k]%prime)};};
        for(size_t j=0;j<block;++j) {
            auto low=at(j),t=times(at(block+j),{s0,s1});
            if((uint64_t(low[0])+t[0])%prime!=z[0][j] || (uint64_t(low[1])+t[1])%prime!=z[1][j]) return false;
        }
        return true;
    }
};
// Separate-pass check with any point family (control variant).
template<class P> bool certified_with(auto const& a,auto const& b,auto const& c) {
    if(c.size()!=a.size()+b.size()-1) return false;
    P pts;
    if(!pts.draw()) return false;
    auto fold=[&](auto const& in) {
        stream_fold<P::Q> f;
        uint32_t w[P::Q];pts.power(w,0);
        size_t full=in.size()/4*4;
        for(size_t i=0;i<full;i+=4) {
            u32x4 words;std::memcpy(&words,in.data()+i,16);
            f.add(i,words,w);
            if((i+4)%block==0) pts.step(w);
            if((i+4)%(16*block)==0) f.flush();
        }
        if(full<in.size()) {u32x4 words{};for(size_t j=full;j<in.size();++j)words[j-full]=in[j];f.add(full,words,w);}
        return f.finish();
    };
    return pts.agree(fold(a),fold(b),fold(c));
}
"""

def with_folds(s):
    return once(s, "// Distinct x^64-s are coprime.", folds + "\n// Distinct x^64-s are coprime.")

def fused(s, family):
    s = with_folds(s)
    start = s.index("namespace cubic_fft {")
    h, c = s[:start], s[start:]
    # Draw the points before any lift; the cubic path uses no other randomness and never reads them.
    c = once(c, "    phasevector<2> l(0),m(0);\n",
             f"""    using points=product_check::{family};
    points pts;
    if(!pts.draw()) return false;
    constexpr int Q=points::Q;
    product_check::stream_fold<Q> fold_a,fold_b,fold_c;
    // Row weights s^(index/64) of the two halves of an operand, and of the four quarters of the answer.
    uint32_t wa[2][Q],wb[2][Q],wc[4][Q];
    for(int k=0;k<2;++k){{pts.power(wa[k],k*h/64);pts.power(wb[k],k*h/64);}}
    for(int k=0;k<4;++k) pts.power(wc[k],(k%2*h+k/2*n)/64);
    phasevector<2> l(0),m(0);
""")
    c = once(c, """    auto real_fill=[&]<int operand>(auto& out) {
        for(size_t i=0;i<h;i+=flen) {
""", """    auto real_fill=[&]<int operand>(auto& out) {
        for(size_t i=0;i<h;i+=flen) {
            if constexpr(operand==1) {
                u32x4 lo,hi;std::memcpy(&lo,b.data()+i,16);std::memcpy(&hi,b.data()+h+i,16);
                fold_b.add(i,lo,wb[0]);fold_b.add(i,hi,wb[1]);
                if((i+flen)%64==0){pts.step(wb[0]);pts.step(wb[1]);}
                if((i+flen)%512==0) fold_b.flush();
            }
""")
    c = once(c, """    for(size_t i=0;i<h;i+=flen) {
        auto [r,u]=read.template operator()<0>(i);
""", """    static_assert(flen==4);
    for(size_t i=0;i<h;i+=flen) {
        {
            u32x4 lo,hi;std::memcpy(&lo,a.data()+i,16);std::memcpy(&hi,a.data()+h+i,16);
            fold_a.add(i,lo,wa[0]);fold_a.add(i,hi,wa[1]);
            if((i+flen)%64==0){pts.step(wa[0]);pts.step(wa[1]);}
            if((i+flen)%512==0) fold_a.flush();
        }
        auto [r,u]=read.template operator()<0>(i);
""")
    c = once(c, "        save_pair(i,low);save_pair(h+i,high);\n    }\n",
             """        save_pair(i,low);save_pair(h+i,high);
        // Fold the 32 words just stored: quarters at 0, h, n, n+h share bucket i%64.
        for(int k=0;k<4;++k) {
            const uint32_t* q=answer.data()+(k%2*h+k/2*n)+i;
            u32x4 w0,w1;std::memcpy(&w0,q,16);std::memcpy(&w1,q+4,16);
            fold_c.add(i,w0,wc[k]);fold_c.add(i+4,w1,wc[k]);
        }
        if((i+8)%64==0) for(int k=0;k<4;++k) pts.step(wc[k]);
        if((i+8)%256==0) fold_c.flush();
    }
""")
    # The fold covers all 2n words; the top one is zero in the exact product.
    c = once(c, "    if(!product_check::certified(a,b,answer)) return false;\n",
             "    if(!pts.agree(fold_a.finish(),fold_b.finish(),fold_c.finish())) return false;\n")
    return h + c

store("regular-fused4-cubic-padded-short", fused(base, "scalar_points"))
store("regular-fused2-cubic-padded-short", fused(base, "extension_point"))
ext = with_folds(base)
start = ext.index("namespace cubic_fft {")
ext = ext[:start] + once(ext[start:], "    if(!product_check::certified(a,b,answer)) return false;\n",
                         "    if(!product_check::certified_with<product_check::extension_point>(a,b,answer)) return false;\n")
store("regular-ext2-cubic-padded-short", ext)
