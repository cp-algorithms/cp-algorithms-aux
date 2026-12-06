"""998244353: one random cubic-field quotient as the product check. t^3 = t + 1 is irreducible modulo this prime."""
from prepare import here, store, work
from quarters import once

previous = (here / "extension-check.hpp").read_text()
previous = once(previous, "// F_p[t]/(t^3-t-2). For p=1,000,000,007 this cubic has gcd 1 with t^p-t.\nstatic_assert(prime==1000000007);",
                "// F_p[t]/(t^3-t-1). For p=998244353 this cubic has gcd 1 with t^p-t.\nstatic_assert(prime==998244353);")
previous = once(previous, "return {uint32_t((d0+2*d3)%prime),uint32_t((d1+d3+2*d4)%prime),uint32_t((d2+d4)%prime)};",
                "return {uint32_t((d0+d3)%prime),uint32_t((d1+d3+d4)%prime),uint32_t((d2+d4)%prime)};")
ops = previous[:previous.index("auto block_powers(")]
a = previous.index("field_value evaluate(")
b = previous.index("    field_value result{};", a)
fold = once(previous[a:b], "field_value evaluate(auto const& input,field_value point,std::span<const field_value> weights)",
            "std::array<field_value,check_block> fold_blocks(auto const& input,std::span<const field_value> weights)")
fold += """
    std::array<field_value,check_block> result{};
    for(size_t j=0;j<check_block;++j)for(size_t q=0;q<3;++q) {
        auto l=lo[q][j%2][j/8][j/2%4],h=hi[q][j%2][j/8][j/2%4];
        result[j][q]=((static_cast<unsigned __int128>(h)<<32)+l)%prime;
    }
    return result;
}
"""
tail = once((here / "cubic-block-certificate.hpp").read_text(), "// In the original basis t³=t+2,", "// In the original basis t³=t+1,")
new = (ops + fold + tail).replace("EXTENSION_BLOCK", "64")
for name in ("regular-half-cubic-padded-short",):
    base = (work / (name + ".cpp")).read_text()
    i = base.index("constexpr size_t block=64;", base.index("namespace product_check {"))
    j = base.index("\n}\n\nnamespace centered {", i)
    store(name.replace("regular-half-cubic", "regular-certified-cubic"), base[:i] + new + base[j:])
