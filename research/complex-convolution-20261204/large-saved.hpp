        // In the standalone client both operand arrays are owned. Preserve
        // their lifted digits in their original words for the conjugate FFT.
        template<bool negative> static void saved_gaussian(cvector& c,std::span<uint32_t> input,u64x4 state) {
            constexpr size_t n=1<<24, block=1<<18;
            constexpr double iq=31348./998244353.,it=3943./998244353.;
            constexpr size_t gap=cvector::cache_gap;
            c.r.resize(n/flen+64*gap);
            u32x8 words{};
            for(size_t off=0;off<n;off+=block) {
                auto* dst=reinterpret_cast<double*>(c.r.data()+off/flen+(off/block)*gap);
                size_t count=off<input.size()?std::min(block,input.size()-off):0;
                for(size_t j=0;j<count;j+=flen) {
                    size_t left=std::min(flen,count-j);
                    u32x4 bits{};
                    if(left==flen) std::memcpy(&bits,input.data()+off+j,sizeof(bits));
                    else std::memcpy(&bits,input.data()+off+j,left*sizeof(uint32_t));
                    vftype re,im;
                    if constexpr(!negative) {
                        auto v=__builtin_convertvector(i32x4(bits),vftype);
                        if((j&7)==0) {state^=state<<13;state^=state>>7;state^=state<<17;words=u32x8(state);}
                        auto draw=(j&7)?__builtin_shufflevector(words,words,1,3,5,7):__builtin_shufflevector(words,words,0,2,4,6);
                        auto noise=__builtin_convertvector(i32x4(draw),vftype)*0x1p-32;
                        auto q=round(v*iq+noise),t=round(v*it+noise);
                        re=v-31348.*q-3943.*t; im=-3943.*q+31348.*t;
                        auto x=__builtin_convertvector(re,i32x4),y=__builtin_convertvector(im,i32x4);
                        auto packed=(u32x4(x+(y>>3))&65535)|(u32x4(y)<<16);
                        if(left==flen) std::memcpy(input.data()+off+j,&packed,sizeof(packed));
                        else std::memcpy(input.data()+off+j,&packed,left*sizeof(uint32_t));
                    } else {
                        auto y=i32x4(bits)>>16,x=(i32x4(bits<<16)>>16)-(y>>3);
                        re=__builtin_convertvector(x,vftype);im=-__builtin_convertvector(y,vftype);
                    }
                    _mm256_stream_pd(dst+2*j,__m256d(re));_mm256_stream_pd(dst+2*j+flen,__m256d(im));
                }
                for(size_t j=(count+flen-1)/flen*flen;j<block;j+=flen) {
                    _mm256_stream_pd(dst+2*j,__m256d(vz));_mm256_stream_pd(dst+2*j+flen,__m256d(vz));
                }
            }
            _mm_sfence();
        }
