"""Read packed Gaussian digits in the top butterfly of both full-size FFTs."""
from prepare import here, store
from quarters import once

source = (here / "large-centered-short.cpp").read_text()
mark = "        static constexpr size_t sweep_tile = 256;"
source = once(source,mark,"""        template<bool negative> static vpoint unpack_gaussian(uint32_t const* src) {
            u32x4 bits;
            std::memcpy(&bits,src,sizeof(bits));
            i32x4 im=i32x4(bits)>>16,re=(i32x4(bits<<16)>>16)-(im>>3);
            return {__builtin_convertvector(re,vftype),
                    __builtin_convertvector(negative ? -im : im,vftype)};
        }
""" + mark)
mark = "                i32x4 bits{};\n                if(idx + 4 <= fa.count)"
source = once(source,mark,"""                if constexpr(Fuse==2)return unpack_gaussian<Neg>(fa.src+idx);
""" + mark)
source = once(source,"top && Fuse == 1 && !inverse","top && Fuse != 0 && !inverse")
source = once(source,"template<bool Neg, bool Fused = fuse_forward, bool Square = false>",
              "template<bool Neg, int Fused = fuse_forward, bool Square = false>")
assert source.count("sweep_tile, 1, Neg,2>") == 2
source = source.replace("sweep_tile, 1, Neg,2>","sweep_tile, Fused, Neg,2>")

mark = "        static void mul_branches(auto& a, auto const& b, bool square) {"
source = once(source,mark,"""        // Stochastic Gaussian lift for p=31348^2+3943^2. Shearing the real
        // coordinate by floor(im/8) puts both coordinates in signed 16-bit words.
        static void pack_gaussian(std::span<uint32_t> input,u64x4 state) {
            constexpr uint32_t p=998244353,root=911660635;
            static_assert(31348*31348+3943*3943==p && (31348+3943ull*root)%p==0);
            for(size_t i=0;i<input.size();i+=8) {
                state^=state<<13;state^=state>>7;state^=state<<17;
                u32x8 rnd=u32x8(state);
                auto four=[&](size_t j,u32x4 bits) {
                    i32x4 x;
                    std::memcpy(&x,input.data()+j,sizeof(x));
                    auto v=__builtin_convertvector(x,vftype);
                    auto noise=__builtin_convertvector(i32x4(bits),vftype)*0x1p-32;
                    auto q=round(v*(31348./p)+noise),t=round(v*(3943./p)+noise);
                    auto re=__builtin_convertvector(v-31348.*q-3943.*t,i32x4);
                    auto im=__builtin_convertvector(31348.*t-3943.*q,i32x4);
                    auto packed=(u32x4(re+(im>>3))&65535)|(u32x4(im)<<16);
                    std::memcpy(input.data()+j,&packed,sizeof(packed));
                };
                four(i,__builtin_shufflevector(rnd,rnd,0,2,4,6));
                four(i+4,__builtin_shufflevector(rnd,rnd,1,3,5,7));
            }
        }
        template<bool packed=false> static void mul_branches(auto& a,auto& b,bool square) {""")
mark = "            for(bool negative: {false, true}) {\n                if(n == (1 << 24)) {"
source = once(source,mark,"""            if constexpr(packed) {
                static_assert(base::mod()==998244353);
                assert(!square && n==(1u<<24) && as==n && bs==n);
                pack_gaussian(std::span(a).first(n),seed_a);
                pack_gaussian(std::span(b),seed_b);
                A.r.resize(n/flen+64*cvector::cache_gap);
                B.r.resize(n/flen+64*cvector::cache_gap);
            }
""" + mark)
mark = "                    if constexpr(cvector::fuse_forward) {"
source = once(source,mark,"""                    if constexpr(packed) {
                        auto run=[&]<bool conjugate>() {
                            PACKED_PRODUCT
                        };
                        if(negative!=(root!=911660635))run.template operator()<true>();
                        else run.template operator()<false>();
                    } else if constexpr(cvector::fuse_forward) {""")
mark="        else if (!constant_product(a,b) && !centered::multiply(a,b)) gaussian_ring::mul_branches(a,b,false);"
source=once(source,mark,"""        else if (!constant_product(a,b) && !centered::multiply(a,b)) {
            if(n==(1u<<24) && m==n)gaussian_ring::mul_branches<true>(a,b,false);
            else gaussian_ring::mul_branches(a,b,false);
        }""")
direct="""cvector::fuse_args fa{a.data(),n},fb{b.data(),n};
                            A.template cache_product<conjugate,2>(B,fa,fb);"""
expand="""auto expand=[&](cvector& dest,uint32_t const* src) {
                                for(size_t block=0;block<n;block+=1u<<18) {
                                    auto* dst=dest.r.data()+block/flen+(block>>18)*cvector::cache_gap;
                                    for(size_t i=0;i<(1u<<18);i+=flen) {
                                        auto v=cvector::template unpack_gaussian<conjugate>(src+block+i);
                                        _mm256_stream_pd(&real(dst[i/flen])[0],__m256d(real(v)));
                                        _mm256_stream_pd(&imag(dst[i/flen])[0],__m256d(imag(v)));
                                    }
                                }
                                _mm_sfence();
                            };
                            expand(A,a.data());expand(B,b.data());
                            A.template cache_product<conjugate>(B);"""
for label,body in (("sweep",direct),("expand",expand)):
    store("large-packed-"+label,once(source,"PACKED_PRODUCT",body))
