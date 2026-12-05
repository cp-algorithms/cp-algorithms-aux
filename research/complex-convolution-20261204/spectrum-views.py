"""Compare owning the complex spectra separately with slices of one allocation."""
from prepare import here,store
from quarters import once

def views(s):
    a=s.index("template<int Phase> struct phasevector")
    head,s=s[:a],s[a:]
    s=once(s,"template<int Phase> struct phasevector {\n        spectrum_vector r;",
           """template<int Phase,class Storage=spectrum_vector> struct phasevector {
        Storage r;
        explicit phasevector(std::span<vpoint> view) requires std::is_same_v<Storage,std::span<vpoint>>
            : r(view) {}""")
    return head+s

def space(blocks,mode):
    if mode=="separate":
        return f"""    std::array<spectrum_vector,{blocks}> owner;
    for(auto& buffer:owner)buffer.resize(h/flen);
    auto buffer=[&](size_t j) {{return std::span(owner[j]);}};"""
    gap=65 if mode=="spread" else 0
    return f"""    constexpr size_t gap={gap};
    const size_t group=h/flen;
    spectrum_vector owner({blocks}*group+{blocks-1}*gap);
    auto buffer=[&](size_t j) {{return std::span(owner).subspan(j*(group+gap),group);}};"""

def billion(mode):
    s=views((here/"billion-packed-cubic.cpp").read_text())
    start=s.index("namespace cubic_fft {")
    head,body=s[:start],s[start:]
    body=once(body,"    phasevector<2> l(0),m(0);\n    l.r.resize(h/flen);m.r.resize(h/flen);",
              space(4,mode)+"\n    phasevector<2,std::span<vpoint>> l(buffer(0)),m(buffer(1));")
    body=once(body,"""    phasevector<8> x(0),y(0);
    phasevector<9> z(0),w(0);
    x.r.resize(h/flen);z.r.resize(h/flen);m.r.swap(y.r);""",
              """    phasevector<8,std::span<vpoint>> x(buffer(2)),y(buffer(1));
    phasevector<9,std::span<vpoint>> z(buffer(3)),w(buffer(1));""")
    body=once(body,"    product(x,y);y.r.swap(w.r);","    product(x,y);")
    return head+body

def regular(mode):
    s=views((here/"regular-bounded-packed.cpp").read_text())
    start=s.index("namespace packed_fft {")
    head,body=s[:start],s[start:]
    mark="// Both parsed word arrays are consumed."
    body=once(body,mark,"""template<int phase>
void view_product(std::span<vpoint> left,std::span<vpoint> right) {
    phasevector<phase,std::span<vpoint>> x(left),y(right);
    x.forward();y.forward();x.multiply(y);
}
"""+mark)
    body=once(body,"void store_fold(spectrum_vector& dest","void store_fold(std::span<vpoint> dest")
    body=once(body,"    spectrum_vector x(h/flen),y(h/flen);",
              "    static_assert(p==998244353);\n"+space(2,mode)+"\n    auto x=buffer(0),y=buffer(1);")
    body=once(body,"u64x4& lo,u64x4& hi,spectrum_vector& dest","u64x4& lo,u64x4& hi,std::span<vpoint> dest")
    a=body.index("    spectrum_vector saved;")
    b=body.index("    multiply_quarter<6>",a)
    body=body[:a]+"""    for (size_t i=0;i<h;i+=8) {
        auto at_i=project(plain,i/flen);
        next.template operator()<6>(i);
        save(b,i,at_i);
    }
"""+body[b:]
    a=body.index("        } else {\n            s=project([&](size_t j){return (saved[j]+x[j])")
    b=body.index("\n        }",a+12)
    body=body[:a]+body[b:]
    for phase in [0,4,2,6]:
        body=once(body,f"    multiply_quarter<{phase}>(x,y);",f"    view_product<{phase}>(x,y);")
    return head+body

for name,build in [("billion",billion),("regular",regular)]:
    for mode in ("separate","together","spread"):
        store(name+"-views-"+mode,build(mode))
