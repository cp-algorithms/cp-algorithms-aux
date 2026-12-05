"""Let the Gaussian kernel consume the words produced by the exact reader."""
from prepare import here, store, work

source = (work / "large-matched.cpp").read_text()
start = source.index("        static void mul_branches(")
end = source.index("        static void mul_single(", start)
branch = source[start:end]
assert branch.count("big_vector<base> a_upper") == 1 and branch.count("std::span<base const>") == 4
branch = branch.replace("big_vector<base> a_upper",
                        "using entry = typename std::remove_reference_t<decltype(a)>::value_type;\n"
                        "            big_vector<entry> a_upper").replace("std::span<base const>", "std::span<entry const>")
source = source[:start] + branch + source[end:]
start = source.rindex("using base = cp_algo::math::modint<998244353>;")
words = source[:start] + (here / "word-main.cpp").read_text()
store("gaussian-words", words)
mark = "void read_words(io::Reader&"
assert words.count(mark)==1 and words.count("if constexpr (plain) gaussian_ring::mul_branches(a,b,false);")==1
constant = words.replace(mark, (here/"constant.hpp").read_text()+"\n"+mark)
constant = constant.replace("if constexpr (plain) gaussian_ring::mul_branches(a,b,false);",
                            "if constexpr (plain) {\n"
                            "        if (!constant_product(a,b)) gaussian_ring::mul_branches(a,b,false);\n"
                            "    }")
store("gaussian-interval", constant)
