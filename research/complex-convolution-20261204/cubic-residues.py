"""Screen two exact ways to project the rounded cubic FFT coordinates."""
from prepare import here,store
from quarters import once

base=(here/"billion-cubic-split-verified-batched.cpp").read_text()
start=base.index("template<size_t j> u32x8 project_three(")
end=base.index("constexpr double sr=",start)
signed=base[start:end]
signed=once(signed,"u64x4 even{},odd{};","u64x4 even=u64x4{}+2ull*p*p,odd=even;")
signed=signed.replace("_mm256_mul_epu32","_mm256_mul_epi32")
signed=once(signed,"3*p^2 < p*2^32. One REDC and one conditional subtraction suffice.","Three signed products plus 2*p^2 are between zero and 3.5*p^2 < 2^32*p.")
signed=once(signed,"3ULL*p<(1ULL<<32)","7ULL*p<(2ULL<<32)")
s=base[:start]+"""u32x4 signed_residue(vftype x) {
    x=round(x);
    auto q=round(x*(1.0/p));
    return u32x4(_mm256_cvttpd_epi32(_mm256_fnmadd_pd(__m256d(q),_mm256_set1_pd(p),__m256d(x))));
}
"""+signed+base[end:]
source=once(s,"return std::array{centered::residue(raw[0]),centered::residue(raw[1]),centered::residue(raw[2])};",
            "return std::array{signed_residue(raw[0]),signed_residue(raw[1]),signed_residue(raw[2])};")
store("billion-cubic-signed-project",source)
s=base[:end]+(here/"cubic-residues.hpp").read_text()+"\n"+base[end:]
s=once(s,"return std::array{centered::residue(raw[0]),centered::residue(raw[1]),centered::residue(raw[2])};",
       "return direct_projection(raw);")
s=once(s,"std::array<std::array<u32x4,3>,2> low,high;","std::array<four_words,2> low,high;")
start=s.index("            std::array<u32x8,3> joined;",s.index("const vpoint invs{"))
end=s.index("\n        };",start)
s=s[:start]+"""            for(size_t j=0;j<2;++j) {
                auto packed=__builtin_shufflevector(values[0][j],values[1][j],0,1,2,3,4,5,6,7);
                save(answer,j*n+k,packed);
            }"""+s[end:]
store("billion-cubic-direct-project",s)
