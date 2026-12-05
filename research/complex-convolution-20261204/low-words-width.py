"""Determine the common nine-digit case from output words already in registers."""
from prepare import here, store
from quarters import once

source=(here/"billion-low-words.cpp").read_text()
prefix="#include <unistd.h>\n\nnamespace product_check {"
source=once(source,prefix,"""#include <unistd.h>

static bool nine_digits(cp_algo::u32x8 maximum) {
    auto wide=_mm256_cmpgt_epi32(__m256i(maximum),_mm256_set1_epi32(999999999));
    return _mm256_testz_si256(wide,wide);
}

namespace product_check {""")
start=source.index("namespace cubic_fft {")
head,cubic=source[:start],source[start:]
cubic=once(cubic,"bool multiply(Words& a,Words const& b) {","bool multiply(Words& a,Words const& b,bool& narrow) {")
cubic=once(cubic,"    if (!centered::multiply(a,b) && !cubic_fft::multiply(a,b))",
           "    bool narrow=false;\n    if (!centered::multiply(a,b) && !cubic_fft::multiply(a,b,narrow))")
cubic=once(cubic,"        for (size_t j=0; j<k; ++j) largest = std::max(largest,a[i+j]);",
           "        if(!narrow)for (size_t j=0; j<k; ++j) largest = std::max(largest,a[i+j]);")
check="    if(!product_check::certified(a,b,answer)) return false;"
end="    a.swap(answer);return true;"

interpolated=once(cubic,"    for(size_t i=0;i<h;i+=8) {","    u32x8 maximum{};\n    for(size_t i=0;i<h;i+=8) {")
interpolated=once(interpolated,"            save(answer,k,project_three<0>(joined));save(answer,n+k,project_three<1>(joined));",
                  """            auto lo=project_three<0>(joined),hi=project_three<1>(joined);
            save(answer,k,lo);save(answer,n+k,hi);
            auto both=_mm256_max_epu32(__m256i(lo),__m256i(hi));
            maximum=u32x8(_mm256_max_epu32(__m256i(maximum),both));""")
store("billion-width-projection",head+once(interpolated,end,"    narrow=nine_digits(maximum);\n"+end))

folded=once(head,"std::array<remainder,4> fold_four(auto const& input,std::array<uint32_t,4> const& points) {",
            """template<bool digits=false>
std::array<remainder,4> fold_four(auto const& input,std::array<uint32_t,4> const& points,u32x8* observed=nullptr) {
    u32x8 maximum{};""")
folded=once(folded,"                auto ev=__m256i(vals)", """                if constexpr(digits)maximum=u32x8(_mm256_max_epu32(__m256i(maximum),__m256i(vals)));
                auto ev=__m256i(vals)""")
folded=once(folded,"    std::array<remainder,4> values;","    if constexpr(digits)*observed=maximum;\n    std::array<remainder,4> values;")
folded=once(folded,"bool certified(auto const& a,auto const& b,auto const& c) {",
            "template<bool digits=false> bool certified(auto const& a,auto const& b,auto const& c,u32x8* observed=nullptr) {")
folded=once(folded,"z=fold_four(c,points)","z=fold_four<digits>(c,points,observed)")
store("billion-width-check",folded+once(cubic,check,"""    u32x8 maximum{};
    if(!product_check::certified<true>(a,b,answer,&maximum))return false;
    narrow=nine_digits(maximum);"""))
