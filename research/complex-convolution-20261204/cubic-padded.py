"""Try the cubic FFT on dense unequal inputs without exposing raw padding to its certificate."""
from prepare import work,store
from quarters import once
s=(work/"billion-cubic-split-verified-batched.cpp").read_text()
mark="bool dense_words(io::Reader& in, io::Writer& out, size_t n, size_t m)"
fn="""template<class Words>
bool padded_cubic(Words& a,Words& b,size_t span) {
    const size_t n=a.size(),m=b.size();
    if(n==span && m==span)return cubic_fft::multiply(a,b);
    if(std::min(n,m)<3*span/4)return false;
    a.resize(span,uint32_t{});b.resize(span,uint32_t{});
    bool ok=cubic_fft::multiply(a,b);
    b.resize(m);a.resize(ok ? n+m-1 : n);
    return ok;
}
"""
s=once(s,mark,fn+"\n"+mark)
s=once(s,"!cubic_fft::multiply(a,b)) {","!padded_cubic(a,b,half)) {")
store("billion-cubic-padded",s)
