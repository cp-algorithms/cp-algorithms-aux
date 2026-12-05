"""Instrument the current 998244353 solvers behind a byte-identical I/O driver."""
from prepare import here,work,store
from quarters import once

fft=(here/"regular-bounded-packed.cpp").read_text()
ntt=(work/"409465.cpp").read_text()
start="// lib/io/fixed32.hpp\n"
end="// Fixed-width output of values < 10^9"
io=fft[fft.index(start):fft.index(end)]
writer=fft[fft.index(end):fft.index("}  // namespace fields10")+len("}  // namespace fields10")]
timing="""
#include <ctime>
#include <cstdio>
namespace measured {
long long samples[6];
int position;
void mark() {
    timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts);
    samples[position++]=1000000000LL*ts.tv_sec+ts.tv_nsec;
}
void read(io::Reader& in,uint32_t* dst,size_t n) {
    const size_t fixed=n>2?n-2:0;
    if(fixed)io::read_fixed(in,dst,fixed);
    io::read_bulk(in,dst+fixed,n-fixed);
}
void write(io::Writer& out,uint32_t const* values,size_t n) {
    alignas(64) std::array<char,fields10::kTextBytes> text;
    for(size_t i=0;i<n;i+=fields10::kBlock) {
        size_t k=std::min(n-i,fields10::kBlock);
        fields10::write(out,values+i,k,text.data(),i+k==n);
    }
    out.flush();mark();
    for(int j=1;j<position;++j) std::fprintf(stderr,"%lld%c",samples[j]-samples[j-1],j+1==position?'\\n':' ');
}
}
"""
fft=once(fft,writer,writer+timing)
a=fft.index("    auto read = [&](auto& xs)",fft.index("bool dense_words("))
b=fft.index("    if (!centered::multiply(a,b))",a)
fft=fft[:a]+"""    measured::mark();
    measured::read(in,a.data(),n);measured::read(in,b.data(),m);measured::mark();
"""+fft[b:]
a=fft.index("    constexpr size_t block",a)
b=fft.index("    return true;",a)
fft=fft[:a]+"    measured::mark(); measured::write(out,a.data(),need);\n"+fft[b:]
fft=once(fft,"int main() {\n    io::Reader in;","int main() {\n    measured::mark(); io::Reader in;")
fft=once(fft,"    if (dense_words(in,out,n,m))","    measured::mark(); if (dense_words(in,out,n,m))")
store("profile-998-fft",fft)

a=ntt.index("// lib/io/bulk32.hpp\n");b=ntt.index("// lib/ntt/ntt.hpp\n",a)
ntt=ntt[:a]+io+ntt[b:]
a=ntt.index("// problems/convolution/convolution_mod/fields.hpp\n");b=ntt.index("}  // namespace fields",a)+len("}  // namespace fields")
ntt=ntt[:a]+writer+timing+"\nnamespace fields {using fields10::kTextBytes;}"+ntt[b:]
a=ntt.index("namespace fixed_width {");b=ntt.index("template <class Multiplier>",a)
ntt=ntt[:a]+ntt[b:]
a=ntt.index("    Multiplier product(n, m);");b=ntt.index("\n}",a)
ntt=ntt[:a]+"""    io::Writer out; Multiplier product(n,m); measured::mark();
    measured::read(in,product.a(),n);measured::read(in,product.b(),m);measured::mark();
    auto ptr=product.multiply();measured::mark();
    measured::write(out,ptr,n+m-1);"""+ntt[b:]
ntt=once(ntt,"void solve() {\n    io::Reader in;","void solve() {\n    measured::mark();io::Reader in;")
ntt=once(ntt,"    if (Product::fits(n, m))","    measured::mark();if (Product::fits(n, m))")
a=ntt.index("#ifdef __ELF__",ntt.index("void solve() {"));b=ntt.index("#endif",a)+len("#endif")
ntt=ntt[:a]+ntt[b:]
assert all(s.count(io)==s.count(writer)==s.count(timing)==1 for s in [fft,ntt])
store("profile-998-ntt",ntt)
