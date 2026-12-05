"""Scale the checked real convolution to the existing padded 2^24-point FFT."""
from prepare import here, work, store
from quarters import once

regular=(here/"regular-bounded-packed.cpp").read_text()
billion=(here/"billion-packed-cubic.cpp").read_text()
large=(work/"large-short-gaussian-8192.cpp").read_text()
start=regular.index("namespace shallow {")
common=regular[start:regular.index("inline double now()",start)]
a=regular.index("template<W P> struct arithmetic",start)
common+=regular[a:regular.index("// A short geometric recurrence",a)]+"}\n"
start=billion.index("namespace product_check {")
check=billion[start:billion.index("namespace centered {",start)].replace("1000000007","998244353")
check=once(check,"constexpr size_t block=64;","constexpr size_t block=2048;")
a=check.index("remainder fold(")
check=check[:a]+check[check.index("// Read all four",a):]
check=check.replace("x^64-s","x^2048-s").replace("deg(error)/64","deg(error)/2048")
start=regular.index("namespace centered {")
center=regular[start:regular.index('\n#line 6 "',start)]
center=once(center,"    uint32_t low, high;","    uint32_t low, high, mean;")
center=once(center,"return (low + high) / 2;","return mean;")
center=once(center,"return high - center();","return std::max(high-mean,mean-low);")
center=once(center,"range r{prime, 0};","range r{prime, 0, 0};\n    uint64_t sum=0;")
center=once(center,"r.low = std::min(r.low, x);","sum+=x;\n        r.low = std::min(r.low, x);")
center=once(center,"    return r;","    r.mean=(sum+count/2)/count;\n    return r;")
center=once(center,"    fft.at(i) = ","    auto* out=fft.r.data()+i/flen+(i>>18)*cvector::cache_gap;\n    out[0] = ")
center=once(center,"    fft.at(i+flen) = ","    out[1] = ")
center=once(center,"if (n != b.size() || n < 8192 || n > (1u << 19) || !std::has_single_bit(n)) return false;",
            "if(n!=(1u<<24) || b.size()!=n) return false;")
center=once(center,"auto fits = [n](range x, range y) {","auto fits = [](range x, range y) {")
center=once(center,"return static_cast<unsigned __int128>(n) * x.radius() * y.radius() <= (uint64_t(1) << 54);",
            """// Screen by the size of centered products. The four polynomial checks
        // decide whether their rounded coefficients can be used.
        return uint64_t(x.radius())*y.radius()<=(uint64_t(1)<<36);""")
center=once(center,"    if (!constant) {\n        x.r.resize(n/flen);\n        y.r.resize(n/flen);\n    }",
            """    if(constant) return false;
    x.r.resize(n/flen+64*cvector::cache_gap);
    y.r.resize(n/flen+64*cvector::cache_gap);""")
center=once(center,"""    if (!constant) {
        x.forward();
        y.forward();
        x.multiply(y);
    }""","    x.template cache_product<false>(y);")
center=once(center,"auto s = x.at(i)*scale, t = x.at(i+flen)*scale;",
            "auto const* values=x.r.data()+i/flen+(i>>18)*cvector::cache_gap;\n            auto s=values[0]*scale,t=values[1]*scale;")
marker="template<bool plain>\nvoid convolve("
source=once(large,marker,common+check+center+"\n"+marker)
source=once(source,"else if (!constant_product(a,b)) gaussian_ring::mul_branches(a,b,false);",
            "else if (!constant_product(a,b) && !centered::multiply(a,b)) gaussian_ring::mul_branches(a,b,false);")
store("large-checked-real",source)
source=once(source,"if (!constant && !product_check::certified(a,b,answer)) return false;",
            """bool ok=product_check::certified(a,b,answer);
    std::fprintf(stderr,"checked real: %s\\n",ok?"accepted":"rejected");
    if(!ok)return false;""")
store("large-checked-real-trace",source)
