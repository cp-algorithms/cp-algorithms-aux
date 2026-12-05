"""Use one random cubic quotient to check a complex convolution."""
from prepare import here,store,work
from quarters import once

previous=(here/"extension-check.hpp").read_text()
ops=previous[:previous.index("auto block_powers(")]
a=previous.index("field_value evaluate(")
b=previous.index("    field_value result{};",a)
fold=once(previous[a:b],
          "field_value evaluate(auto const& input,field_value point,std::span<const field_value> weights)",
          "std::array<field_value,check_block> fold_blocks(auto const& input,std::span<const field_value> weights)")
fold+="""
    std::array<field_value,check_block> result{};
    for(size_t j=0;j<check_block;++j)for(size_t q=0;q<3;++q) {
        auto l=lo[q][j%2][j/8][j/2%4],h=hi[q][j%2][j/8][j/2%4];
        result[j][q]=((static_cast<unsigned __int128>(h)<<32)+l)%prime;
    }
    return result;
}
"""
new=ops+fold+(here/"cubic-block-certificate.hpp").read_text()
base=(here/"billion-low-words.cpp").read_text()
i=base.index("constexpr size_t block=64;",base.index("namespace product_check {"))
j=base.index("\n}\n\nnamespace centered {",i)
for width in (32,64,128):
    store("billion-block-certificate-"+str(width),base[:i]+new.replace("EXTENSION_BLOCK",str(width))+base[j:])
