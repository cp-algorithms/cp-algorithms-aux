"""Compare stochastic rounding of one cubic lift with field-wide geometric scaling."""
from prepare import work,store
from quarters import once

source=(work/"billion-cubic-split-verified-batched.cpp").read_text()
mark="std::pair<vftype,vpoint> lift(u32x4 words)"
a=source.index(mark);sub=source[a:]
sub=once(sub,mark,mark[:-1]+",vftype noise)")
sub=once(sub,"auto r=[&](double k) {","auto r=[&](double k,vftype random_shift) {")
sub=once(sub,"auto q=round(x*(k/double(p)));","auto q=round(x*(k/double(p))+random_shift);")
sub=once(sub,"auto a=r(quotients[operand][0]),b=r(quotients[operand][1]);",
         "auto a=r(quotients[operand][0],noise),b=r(quotients[operand][1],DITHER_SIGN*noise);")
start=sub.index("template<int operand>\nvoid fill_split(")
# The unsplit fill is never instantiated by this version.
sub=sub[:sub.index("template<int operand>\nvoid fill(")]+sub[sub.index("template<size_t j> u32x8 project_three",0,start):]
sub=once(sub,"    const vpoint s{vz+sr,vz+si};","""    const vpoint s{vz+sr,vz+si};
    u64x4 state{};
    if constexpr(operand==0)state=quadratic<modint<p>>::seed();""")
mark="        auto [u,z]=lift<operand>(lo);auto [v,w]=lift<operand>(hi);"
sub=once(sub,mark,"""        vftype low_noise{},high_noise{};
        if constexpr(operand==0) {
            state^=state<<13;state^=state>>7;state^=state<<17;
            auto bits=simd<int32_t,8>(state);
            low_noise=__builtin_convertvector(__builtin_shufflevector(bits,bits,0,2,4,6),vftype)*DITHER_AMPLITUDE;
            high_noise=__builtin_convertvector(__builtin_shufflevector(bits,bits,1,3,5,7),vftype)*DITHER_AMPLITUDE;
        }
        auto [u,z]=lift<operand>(lo,low_noise);auto [v,w]=lift<operand>(hi,high_noise);""")
for mode,sign,amplitude in [("common","1.","0x1p-32"),("opposite","-1.","0x1p-32"),("half","-1.","0x1p-33")]:
    s=source[:a]+sub.replace("DITHER_SIGN",sign).replace("DITHER_AMPLITUDE",amplitude)
    store("billion-cubic-noise-"+mode+"-control",once(s,"if(!product_check::certified(a,b,answer)) return false;",""))
    store("billion-cubic-noise-"+mode+"-verified",s)
