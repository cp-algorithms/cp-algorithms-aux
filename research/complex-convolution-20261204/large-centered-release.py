"""Retain the two Large shortcuts and remove the small-client implementation branches."""
from prepare import store,work
from quarters import once

s=(work/"large-checked-real-work.cpp").read_text()
start=s.index("namespace shallow {")
end=s.index("template<bool plain>\nvoid convolve(",start)
part=s[start:end]
part=once(part,"    static u32x8 half(u32x8 x) {return (x+(x&1)*P)>>1;}\n","")
part=once(part,"    static u32x8 quarter(u32x8 x) {return half(half(x));}\n","")
part=once(part,"    static W power(W x, uint64_t e) { W y=1; for(;e;e>>=1,x=uint64_t(x)*x%P) if(e&1)y=uint64_t(y)*x%P; return y; }\n","")
part=once(part,"inline uint32_t word(auto const& x) { return x.getr(); }\n","")
part=once(part,"using polynomial = big_vector<product_check::base>;\n","")
part=once(part,"// hide a given wrong answer. Draw fresh points after computing that answer.",
          "// hide a given wrong answer. The numerical result is independent of the points.")
part=once(part,"template<class Words> bool multiply(Words& a, Words const& b) {\n    const size_t n = a.size();\n    if(n!=(1u<<24) || b.size()!=n) return false;",
          """// Modulo X^n-i, a real product stores its low half in the real part and its
// high half in the imaginary part. Subtract the means, then restore their
// contribution by prefix sums. Verify before returning the rounded product.
template<class Words> bool multiply(Words& a, Words const& b) {
    constexpr size_t n=1u<<24;
    if(a.size()!=n || b.size()!=n) return false;""")
part=once(part,"    const bool constant = !ra.radius() || !rb.radius();\n","")
part=once(part,"    if(constant) return false;\n","")
part=once(part,"""        if (!constant) {
            lift(x,i,ax,ca);
            lift(y,i,by,cb);
        }""","""        lift(x,i,ax,ca);
        lift(y,i,by,cb);""")
part=once(part,"""        u32x8 lo{}, hi{};
        if (!constant) {
            auto const* values=x.r.data()+i/flen+(i>>18)*cvector::cache_gap;
            auto s=values[0]*scale,t=values[1]*scale;
            lo = __builtin_shufflevector(residue(real(s)),residue(real(t)),0,1,2,3,4,5,6,7);
            hi = __builtin_shufflevector(residue(imag(s)),residue(imag(t)),0,1,2,3,4,5,6,7);
        }""","""        auto const* values=x.r.data()+i/flen+(i>>18)*cvector::cache_gap;
        auto s=values[0]*scale,t=values[1]*scale;
        auto lo=__builtin_shufflevector(residue(real(s)),residue(real(t)),0,1,2,3,4,5,6,7);
        auto hi=__builtin_shufflevector(residue(imag(s)),residue(imag(t)),0,1,2,3,4,5,6,7);""")
store("large-centered-short",s[:start]+part+s[end:])
