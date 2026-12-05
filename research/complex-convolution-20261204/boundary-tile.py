import runpy
from prepare import work,here,store
from quarters import once
release=runpy.run_path(str(here/"contest-build.py"))["release"]

for tag,p in [("billion",1000000007),("regular",998244353)]:
    src=release((work/(tag+"-packed.cpp")).read_text(),p)
    pvec=src.index("template<int Phase> struct phasevector")
    marker="        static constexpr size_t pre_evals = 1 << 14;"
    method="""        void middle_children(phasevector& b) {
            size_t n=size(),step=n/4;
            prepare_roots(n/16);
            for(size_t off=0;off<n;off+=step) {
                transform<false,0,0,-1,true>(n,false,off,step);
                b.template transform<false,0,0,-1,true>(n,false,off,step);
                dot_fused16<0>(b,off,step);
                transform<true,0,0,-1,true>(n,false,off,step);
            }
        }
"""
    src=src[:pvec]+once(src[pvec:],marker,method+marker)
    at=src.index("// Both parsed word arrays are consumed.")
    end=src.index("\n}\n\nbool dense_words(",at)
    src=src[:at]+(here/"boundary-tile.hpp").read_text()+src[end:]
    src=once(src,f"packed_fft::multiply<{p}>(a,b,length);",f"packed_fft::fused<{p}>(a,b,length);")
    store(tag+"-outer-tile",src)
