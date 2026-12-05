"""Compare a recursively built weight table and a read-only dyadic grid."""
from prepare import work, store
from quarters import once

base = (work / "billion-half-embedding-inverse.cpp").read_text()
first = base.index("        for (size_t i=0;i<block;++i) fine[i]=std::exp(")
last = base.index("\n    }", first)
tree = """        auto fill = [&](auto& values,size_t stride) {
            values[0]=1;
            for(size_t h=1;h<values.size();h*=2) {
                const double step=std::exp(log_magnitude*double(h*stride)/n);
                for(size_t j=0;j<h;++j) values[h+j]=values[j]*step;
            }
        };
        fill(fine,1);
        fill(coarse,block);"""
store("billion-half-dyadic-weights", base[:first]+tree+base[last:])
first = base.index("struct weights {", base.index("namespace cubic_fft {"))
last = base.index("// For M=2^32", first)
grid = """template<double logarithm> struct weights {
    static constexpr size_t block=256, largest=1u<<19, smallest=8192;
    static constexpr size_t levels=std::bit_width(largest/smallest);
    alignas(32) static constexpr auto fine=[] {
        std::array<std::array<double,block>,levels> out{};
        for(size_t l=0;l<levels;++l)
            for(size_t i=0;i<block;++i) out[l][i]=std::exp(logarithm*double(i)/(largest>>l));
        return out;
    }();
    static constexpr auto coarse=[] {
        std::array<double,largest/(2*block)> out{};
        for(size_t j=0;j<out.size();++j) out[j]=std::exp(logarithm*double(j*block)/largest);
        return out;
    }();
    size_t shift;
    double const* lanes;
    explicit weights(size_t n):shift(std::countr_zero(largest/n)),lanes(fine[shift].data()) {}
    vftype at(size_t i) const {
        return vftype(_mm256_load_pd(lanes+i%block))*coarse[(i/block)<<shift];
    }
};
"""
static = base[:first]+grid+base[last:]
static = once(static, "weights rw(n,log_real),cw(n,log_complex);", "weights<log_real> rw(n); weights<log_complex> cw(n);")
static = once(static, "weights ir(n,-log_real),ic(n,-log_complex);", "weights<-log_real> ir(n); weights<-log_complex> ic(n);")
store("billion-half-static-weights", static)
store("billion-half-static-weights-raw", once(static, "    if(!product_check::certified(a,b,answer)) return false;", ""))
