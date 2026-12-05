"""Use the September lane-wise leaf directly on the four Gaussian input folds."""
from prepare import here, repo, store
from quarters import once

old = (repo/".verify-helper/cache/fft-direct-scaled-20260920/lane-fused-18.hpp").read_text()
leaf = old[old.index("inline vpoint cmadd("):old.index("inline void block(")]
start = leaf.index("inline void product(")
end = leaf.index("    auto mulconj=",start)
leaf = leaf[:start]+"inline void leaf(vpoint* A,vpoint* B,vpoint v1) {\n"+leaf[end:]
start = leaf.index("    for(size_t base=0;")
end = leaf.index("        std::array<vpoint,16> a,b;",start)
leaf = leaf[:start]+"    constexpr size_t base=0;\n    auto v2=v1*v1,v3=v1*v2;\n"+leaf[end:]
assert leaf.endswith("    }\n}\n")
leaf = leaf[:-len("    }\n}\n")]+"}\n"
kernel = once((here/"four-lanes.hpp").read_text(),"LEAF_IMPLEMENTATION",leaf)
for name,p,file,call in (("regular",998244353,"regular-bounded-packed","packed_fft::multiply<998244353>(a,b,length);"),
                         ("billion",1000000007,"billion-bounded","shallow::three_left_buffers<1000000007>(a,b,length);")):
    src=(here/(file+".cpp")).read_text()
    marker="bool dense_words(io::Reader& in, io::Writer& out, size_t n, size_t m)"
    src=once(src,marker,kernel+"\n"+marker)
    store(name+"-four-lanes",once(src,call,f"four_lanes::multiply<{p}>(a,b,length);"))
