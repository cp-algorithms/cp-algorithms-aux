"""Try the Large short-operand algorithm with the 998244353 submission's original I/O."""
from prepare import here,store
from quarters import once

source=(here/"regular-bounded-packed.cpp").read_text()
kernel=(here/"short-gaussian.hpp").read_text()
kernel=kernel.replace("std::span<uint32_t const>(b)","std::span<base const>(b)")
kernel=kernel.replace("std::span<uint32_t const>(a)","std::span<base const>(a)")
kernel=once(kernel,"const uint32_t* input = long_first", "const base* input = long_first")
kernel=once(kernel,"std::copy_n(block.begin(), count, a.begin() + start);",
            "for(size_t j=0;j<count;++j)a[start+j].setr(block[j]);")
kernel=once(kernel,"std::copy(carry.begin(), carry.end(), a.begin() + n);",
            "for(size_t j=0;j<overlap;++j)a[n+j].setr(carry[j]);")
marker="using base=cp_algo::math::modint<998244353>;\nint main() {"
source=once(source,marker,"using base=cp_algo::math::modint<998244353>;\n"
            "using gaussian_ring=cp_algo::math::fft::quadratic<base>;\n"+kernel+"\nint main() {")
original="    if(n&&m)cp_algo::math::fft::mul(a,b);else a.clear();"
for size in [8192,16384]:
    source_change=f"""    const auto [small,large]=std::minmax(n,m);
    if(small>=64 && small<=2048 && large>=(1u<<17) && large/small>=64)
        short_gaussian_product<{size}>(a,b);
    else if(n&&m)cp_algo::math::fft::mul(a,b);else a.clear();"""
    store("regular-short-gaussian-"+str(size),once(source,original,source_change))
