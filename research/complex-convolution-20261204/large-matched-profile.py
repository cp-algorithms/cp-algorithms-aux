"""Measure the FFT and NTT behind the same parser, input lifetime and formatter."""
from prepare import here, store, work
from quarters import once

fft = (here/"large-unwrapped-release-input.cpp").read_text()
ntt = (work/"409657.cpp").read_text()
regular = (work/"profile-998-fft.cpp").read_text()
clock = regular[regular.index("namespace measured {"):regular.index("\n}\n}",regular.index("void write(io::Writer& out,uint32_t const*"))+4]
fixed = "// lib/io/fixed32.hpp\n"
writer_start = "// Fixed-width output of values < 10^9"
writer_end = "}  // namespace fields10"
io = fft[fft.index(fixed):fft.index(writer_start)]
writer = fft[fft.index(writer_start):fft.index(writer_end)+len(writer_end)]

# Clocks cover the nonoverlapping parts of the tiled FFT. The remaining time
# includes coordinate recovery, CRT recombination and workspace management.
inner = """
#include <ctime>
#include <cstdio>
namespace fft_cost {
    long long totals[5]{};
    long long now() {timespec t; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t); return t.tv_sec*1000000000LL+t.tv_nsec;}
    void record(int j,long long& last){long long t=now();totals[j]+=t-last;last=t;}
}
"""
fft = inner + fft
start = fft.index("        void cache_product(")
end = fft.index("        static constexpr size_t pre_evals",start)
kernel = fft[start:end]
kernel = once(kernel, "            prepare_roots(n / 16); prepare_factor_roots();",
              "            auto tic=fft_cost::now();\n            prepare_roots(n / 16); prepare_factor_roots();\n            fft_cost::record(1,tic);")
for checkpoint, slot in [("sweep forward",2),("blocks",3),("sweep inverse",4)]:
    marker = 'checkpoint("'+checkpoint+'");'
    kernel = once(kernel,marker,"fft_cost::record("+str(slot)+",tic);"+marker)
fft = fft[:start] + kernel + fft[end:]
start = fft.index("        static void fill(cvector& c,")
end = fft.index("        // Lift a range of residues",start)
fill = once(fft[start:end], "            const lattice L;", "            auto tic=fft_cost::now();\n            const lattice L;")
fill = once(fill, '            checkpoint("quadratic init");', '            fft_cost::record(0,tic);\n            checkpoint("quadratic init");')
fft = fft[:start] + fill + fft[end:]
fft = fft[:fft.index("template<bool plain>\nvoid convolve(")]
fft += """
struct fft_product {
    using words=std::vector<uint32_t,raw_alloc<uint32_t>>;
    words left,right;
    fft_product(size_t n,size_t m) {
        if (!gaussian_ring::usable(n,m)) std::abort();
        left.reserve(std::bit_ceil(n+m-1)); left.resize(n); right.resize(m);
    }
    auto a(){return left.data();}
    auto b(){return right.data();}
    auto product() {
        const size_t n=left.size(),m=right.size();
        if (!constant_product(left,right) && !centered::multiply(left,right)) {
            if (n+m-1 <= (1u<<24) && gaussian_ring::length(n,m)==(1u<<23)) gaussian_ring::mul_single(left,right,false);
            else gaussian_ring::mul_branches(left,right,false);
        }
        return left.data();
    }
};
"""

start = ntt.index("// lib/io/fixed32.hpp\n")
end = ntt.index("// lib/ntt/product.hpp\n",start)
ntt = ntt[:start]+io+ntt[end:]
start = ntt.index("// lib/run/early.hpp\n")
write_first = ntt[ntt.index("void write_first(",start):ntt.index("\ntemplate <class Multiplier>",start)]
ntt = inner+ntt[:start]+"\n"+writer+"\n#include <optional>\n"+write_first
ntt += """
template<class Kernel> struct ntt_product {
    size_t n,m;
    Kernel kernel;
    ntt_product(size_t n,size_t m):n(n),m(m),kernel(n,m) {}
    auto a(){return kernel.a();}
    auto b(){return kernel.b();}
    auto product() {
        const size_t length=std::max<size_t>(64,std::bit_ceil(n+m-1)),half=length/2;
        write_first(a(),n,n<=half?half:length);
        write_first(b(),m,m<=half?half:length);
        return kernel.multiply();
    }
};
"""
driver = """
template<class Engine> void run(std::optional<io::Reader>& reader,io::Writer& out,size_t n,size_t m) {
    Engine engine(n,m); measured::mark();
    measured::read(*reader,engine.a(),n); measured::read(*reader,engine.b(),m);
    reader.reset(); measured::mark();
    auto answer=engine.product(); measured::mark();
    measured::write(out,answer,n+m-1);
    for(int j=0;j<5;++j)std::fprintf(stderr,"%lld%c",fft_cost::totals[j],j==4?'\\n':' ');
}
int main() {
    measured::mark();
    std::optional<io::Reader> reader(std::in_place);
    io::Writer out;
    size_t n=reader->read<uint32_t>(),m=reader->read<uint32_t>();
    measured::mark();
    DISPATCH
}
"""
for name, source, dispatch in [
        ("fft",fft,"run<fft_product>(reader,out,n,m);"),
        ("ntt",ntt,"if(ntt::Product::fits(n,m))run<ntt_product<ntt::Product>>(reader,out,n,m);\n    else run<ntt_product<ntt::Convolution>>(reader,out,n,m);")]:
    assert source.count(io)==source.count(writer)==1
    store("profile-large-matched-"+name,source+"\n"+clock+"\n"+driver.replace("DISPATCH",dispatch))
