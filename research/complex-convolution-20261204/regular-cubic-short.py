"""Add the 8,192-point short-operand path of 421803 to the padded 998244353 cubic source."""
from prepare import here, store, work
from quarters import once

alias = "using base=cp_algo::math::modint<998244353>;"
kernel = (here / "short-gaussian.hpp").read_text()
definitions = alias + "\nusing gaussian_ring=cp_algo::math::fft::quadratic<base>;\n" + kernel
signature = "bool dense_words(io::Reader& in, io::Writer& out, size_t n, size_t m) {"
eligibility = """    const size_t large=std::max(n,m),small=std::min(n,m);
    const bool short_product=small>=64 && small<=2048 && large>=(1u<<17) && large/small>=64;
"""
source = (work / "regular-cubic-conditional-padded.cpp").read_text()
source = once(source, "Codex assisted with implementation and testing.", "Codex and Claude assisted with implementation and testing.")
source = once(source, alias, "")
source = once(source, signature, definitions + "\n" + signature + "\n" + eligibility)
dispatch = source.index("    if (length < (1u<<14)", source.index(signature))
end = source.index(" return false;", dispatch)
condition = source[dispatch:end]
source = once(source, condition, condition.replace("if (", "if (!short_product && (", 1) + ")")
source = once(source, "    if (!centered::multiply(a,b) && !cubic()) packed_fft::multiply<998244353>(a,b,length);",
              "    if (short_product) short_gaussian_product<8192>(a,b);\n"
              "    else if (!centered::multiply(a,b) && !cubic()) packed_fft::multiply<998244353>(a,b,length);")
store("regular-cubic-padded-short", source)
