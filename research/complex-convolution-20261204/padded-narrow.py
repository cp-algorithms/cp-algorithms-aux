"""Track the largest output word during interpolation, so the writer skips its per-block width scan."""
import sys
from prepare import store, work
from quarters import once

base = sys.argv[1] if len(sys.argv) > 1 else "billion-stacked-reuse-padded"
s = (work / (base + ".cpp")).read_text()
start = s.index("namespace cubic_fft {")
head, t = s[:start], s[start:]
t = once(t, "spectrum_vector& kept,std::span<uint32_t>& result) {", "spectrum_vector& kept,std::span<uint32_t>& result,bool& narrow) {")
t = once(t, "    for(size_t i=0;i<h;i+=8) {\n        std::array<std::array<u32x4,3>,2> low,high;",
         "    u32x8 maximum{};\n    for(size_t i=0;i<h;i+=8) {\n        std::array<std::array<u32x4,3>,2> low,high;")
t = once(t, "            save(answer,k,project_three<0>(joined));save(answer,n+k,project_three<1>(joined));",
         """            auto lo=project_three<0>(joined),hi=project_three<1>(joined);
            save(answer,k,lo);save(answer,n+k,hi);
            maximum=u32x8(_mm256_max_epu32(__m256i(maximum),_mm256_max_epu32(__m256i(lo),__m256i(hi))));""")
t = once(t, "    kept.swap(w.r);result=answer;return true;",
         """    auto wide=_mm256_cmpgt_epi32(__m256i(maximum),_mm256_set1_epi32(999999999));
    narrow=_mm256_testz_si256(wide,wide);
    kept.swap(w.r);result=answer;return true;""")
t = once(t, "    auto cubic = [&] {", "    bool narrow = false;\n    auto cubic = [&] {")
t = once(t, "if (cubic_fft::multiply(a,b,kept,result)) {", "if (cubic_fft::multiply(a,b,kept,result,narrow)) {")
t = once(t, "        for (size_t j=0; j<k; ++j) largest = std::max(largest,values[i+j]);",
         "        if (!narrow) for (size_t j=0; j<k; ++j) largest = std::max(largest,values[i+j]);")
store(base.replace("billion-", "billion-narrow-", 1), head + t)
