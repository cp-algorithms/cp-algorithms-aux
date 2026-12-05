"""Apply direct-word storage to the accepted four-quarter computation and its narrow path."""
from prepare import here, published, store
from quarters import once

original = published("convolution_mod_1000000007","adamant")
source = once(original, "inline u32x8 load(auto const& input, size_t offset) {",
              """inline uint32_t word(uint32_t x) { return x; }
inline uint32_t word(auto const& x) { return x.getr(); }
inline u32x8 load(auto const& input, size_t offset) {""")
source = once(source,"out[j-offset]=input[j].getr();","out[j-offset]=word(input[j]);")
source = once(source,"* a[i+k+j].getr()", "* shallow::word(a[i+k+j])")
source = once(source,"range bounds(polynomial const& input, size_t count)", "range bounds(auto const& input, size_t count)")
source = once(source,"uint32_t x = input[i].getr();","uint32_t x = shallow::word(input[i]);")
source = once(source,"bool multiply(polynomial& a, polynomial const& b)",
              "template<class Words> bool multiply(Words& a, Words const& b)")
source = once(source,"    polynomial answer(2*n);","    Words answer(2*n);")
large = published("convolution_mod_large","adamant")
allocator = large[large.index("// Grows without initializing"):large.rindex("int main()")]
marker = "using base=cp_algo::math::modint<1000000007>;\nint main()"
source = once(source,marker,allocator+"\nDENSE_HELPER\n"+marker)
source = once(source,"    cp_algo::big_vector<base> a,b(m);",
              "    if (dense_words(in,out,n,m)) return 0;\n    cp_algo::big_vector<base> a,b(m);")
driver = (here / "word-billion.cpp.in").read_text()
bulk = driver.replace("READ_DENSE","io::read_bulk(in,xs.data(),xs.size());")
store("billion-direct-bulk",once(source,"DENSE_HELPER",bulk))
donor = published("convolution_mod_large","Aiyiyi")
fixed = donor[donor.index("// lib/io/fixed32.hpp\n"):donor.index("// lib/ntt/product.hpp\n")]
marker = "// Fixed-width output of values < 10^9"
start = source.index("// lib/io/bulk32.hpp\n")
source = source[:start]+fixed+source[source.index(marker,start):]
guard = """size_t fixed = xs.size()-2;
        io::read_fixed(in,xs.data(),fixed);
        io::read_bulk(in,xs.data()+fixed,2);"""
fixed_source=once(source,"DENSE_HELPER",driver.replace("READ_DENSE",guard))
store("billion-direct-fixed",fixed_source)
store("billion-direct","// Fixed-width reader from Aiyiyi, https://judge.yosupo.jp/submission/409657\n"+fixed_source)
