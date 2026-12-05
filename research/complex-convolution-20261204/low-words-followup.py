"""Screen two independent costs in the 20 ms source with the published I/O."""
from prepare import here, store
from quarters import once

source = (here / "billion-low-words.cpp").read_text()

# Q*U+T*V=p*e on the integral plane. Combining the x*e term into the
# two coefficients before embedding saves a multiplication for all three images.
a = source.index("    auto value=[&](size_t j)", source.index("auto evaluate_words("))
b = source.index("    return std::pair", a)
factored = source[:a] + """    constexpr double q[2][2]={{-5116,1611},{1611,-5116}};
    y-=x*(q[operand][0]/p);
    z-=x*(q[operand][1]/p);
    auto value=[&](size_t j){return y*planes[operand][1][j]+z*planes[operand][2][j];};
""" + source[b:]
store("billion-low-factored", factored)
store("billion-low-factored-raw", once(factored, "    if(!product_check::certified(a,b,answer)) return false;", ""))

# The original loop handles a partial final group at every load. Specialize
# full groups, keeping the identical point sequence and partial-group path.
a = source.index("    for(size_t i=0;i<input.size();i+=block*group)", source.index("std::array<remainder,4> fold_four"))
b = source.index("    std::array<remainder,4> values;", a)
loop = source[a:b]
loop = once(loop, """    for(size_t i=0;i<input.size();i+=block*group) {
        const size_t count=std::min(block*group,input.size()-i);
        const size_t rows=(count+block-1)/block;""", """    auto fold_group=[&]<bool full>(size_t i,size_t count) {
        const size_t rows=full?group:(count+block-1)/block;""")
loop = once(loop, "if(k+8<=i+count) std::memcpy", "if(full || k+8<=i+count) std::memcpy")
assert loop.endswith("    }\n")
loop = loop[:-1] + """;
    size_t i=0;
    for(;input.size()-i>=block*group;i+=block*group)
        fold_group.template operator()<true>(i,block*group);
    if(i<input.size())fold_group.template operator()<false>(i,input.size()-i);
"""
store("billion-low-full-groups", source[:a] + loop + source[b:])
