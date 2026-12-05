"""Instrument the actual three-buffer kernel at the integer projection boundaries."""
import sys
from prepare import here,work,store
from quarters import once

prior=here.parent/"complex-convolution-20261202/goal-22ms/early-quarters"
for tag,p in [("regular",998244353),("billion",1000000007)]:
    variant=tag+"-direct"
    if len(sys.argv)>1:
        variant=sys.argv[1]
        if not variant.startswith(tag+"-"): continue
    s=(work/(variant+".cpp")).read_text()
    s=s[:s.rindex("int main() {")]
    marker="template<int phase>\nvoid multiply_quarter("
    s=once(s,marker,(prior/"capture.hpp").read_text()+"\n"+marker)
    marker="    poly alias_cache;"
    s=once(s,marker,"""    auto stored_left=[&](size_t i,u64x4&) {
        auto const& part=i<h?lower:upper;
        size_t j=(i%h)/flen;
        return std::array{part[j],part[j+1]};
    };
    capture_early_digits(h,basis.inv_scale,stored_left,sa,ha);
"""+marker)
    a=s.index("void three_left_buffers(")
    b=s.index("bool linear_product(",a)
    body=s[a:b]
    marker="    const auto scale=vz+double(flen)/h;"
    body=once(body,marker,"    capture_early_digits(h,basis.inv_scale,[&](size_t i,u64x4&){return read(i);},sb,hb);\n"+marker)
    for phase in (0,4):
        marker=f"    multiply_quarter<{phase}>(work,rhs);"
        body=once(body,marker,marker+"\n    capture_early_output(h,basis.inv_scale,[&](size_t j){return work[j/flen]*scale;});")
    marker="    const auto half_scale=scale*0.5;"
    body=once(body,marker,marker+"""
    capture_early_output(h,basis.inv_scale,[&](size_t j){return (lower[j/flen]+upper[j/flen])*half_scale;});
    capture_early_output(h,basis.inv_scale,[&](size_t j){return vi(upper[j/flen]-lower[j/flen])*half_scale;});""")
    s=s[:a]+body+s[b:]
    main=(prior.parent/"linear-four/probe.cpp").read_text().replace("1000000007",str(p))
    main=once(main,"    uint32_t sizes[2];","    if (std::string_view(argv[1])==\"root\") {std::printf(\"%u\\n\",Q::root); return 0;}\n    uint32_t sizes[2];")
    main=once(main,f"big_vector<modint<{p}>> a", "std::vector<uint32_t, raw_alloc<uint32_t>> a")
    if variant.endswith("-packed"):
        # The last two products are projected separately at +i and -i.
        block=s.index("namespace packed_fft {")
        pre,code=s[:block],s[block:]
        marker="    auto next=[&]<int phase>(size_t i) {"
        code=once(code,marker,"""    for (auto* input : {&a,&b}) {
        auto stored=[&](size_t i,u64x4&) {
            auto q=decode<p>(load(*input,i));
            return std::array<vpoint,2>{vpoint{as_double<0>(q.re),as_double<0>(q.im)*basis.scale},
                                        vpoint{as_double<1>(q.re),as_double<1>(q.im)*basis.scale}};
        };
        capture_early_digits(h,basis.inv_scale,stored,sa,ta);
    }
"""+marker)
        for phase in (0,4,2,6):
            marker=f"    multiply_quarter<{phase}>(x,y);"
            code=once(code,marker,marker+"\n    capture_early_output(h,basis.inv_scale,[&](size_t i){return plain(i/flen);});")
        s=pre+code
        main=once(main,"if (!linear_product<p>(a,b)) return 5;",
                  "packed_fft::multiply<p>(a,b,std::bit_ceil(a.size()+b.size()-1));")
    store((tag if len(sys.argv)==1 else variant)+"-gmp-probe",s+main)
