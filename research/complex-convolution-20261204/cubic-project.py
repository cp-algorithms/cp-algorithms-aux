"""Fold each three-term linear output with a single Montgomery reduction."""
import sys
from prepare import work,store
from quarters import once
regular=sys.argv[1:]==["regular"]
for base in (["regular-cubic-control"] if regular else ["billion-cubic-control","billion-cubic-scaled-direct","billion-parity-control","billion-parity-checked"]):
    s=(work/(base+".cpp")).read_text()
    mark="template<class Words> bool multiply(Words& a,Words const& b) {\n    size_t n=a.size(),half=n/2;"
    helper="""template<size_t j> u32x8 project_three(std::array<u32x8,3> const& z) {
    u64x4 even{},odd{};
    for (size_t k=0;k<3;++k) {
        auto y=_mm256_set1_epi32(uint64_t(projection[j][k])*F::r32%p);
        even+=u64x4(_mm256_mul_epu32(__m256i(z[k]),y));
        odd+=u64x4(_mm256_mul_epu32(__m256i(u64x4(z[k])>>32),y));
    }
    // 3*p^2 < p*2^32. One REDC and one conditional subtraction suffice.
    static_assert(3ULL*p<(1ULL<<32));
    even=montgomery_reduce(even,p,F::inv);odd=montgomery_reduce(odd,p,F::inv);
    return reduce_once(u32x8(even|(odd<<32)),p);
}
"""
    s=once(s,mark,helper+mark)
    a=s.index("        for(size_t j=0;j<2;++j) {\n            auto out=F::add",s.index(mark))
    b=s.index("\n        }",a)+len("\n        }")
    s=s[:a]+"        save(answer,i,project_three<0>(z));save(answer,n+i,project_three<1>(z));"+s[b:]
    store(base+"-fold",s)
