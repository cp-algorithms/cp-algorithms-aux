"""998244353 cubic: fold the upper half's fixed rotation and real scale into its embedding (forward side only)."""
from prepare import store, work
from quarters import once

for base in ("regular-cubic-padded-short", "regular-cubic-conditional-padded-raw"):
    s = (work / (base + ".cpp")).read_text()
    start = s.index("namespace cubic_fft {")
    head, c = s[:start], s[start:]
    rotation = c[c.index("constexpr double sr="):c.index("template<class Words> bool multiply(")]
    c = once(c, rotation, "")
    c = once(c, "template<int operand> auto evaluate_words(", rotation + "template<int operand, bool high> auto evaluate_words(")
    c = once(c, """    auto value=[&](size_t j) {
        auto const& v=planes[operand];""", """    // The upper half always sees the same real scale and complex rotation.
    constexpr auto v = [] {
        std::array<std::array<double,3>,3> result{};
        for (size_t k=0;k<3;++k) {
            const auto& c=planes[operand][k];
            if constexpr(high) result[k]={c[0]*std::exp(log_real/2),sr*c[1]-si*c[2],si*c[1]+sr*c[2]};
            else result[k]={c[0],c[1],c[2]};
        }
        return result;
    }();
    auto value=[&](size_t j) {""")
    c = once(c, "auto read=[&]<int operand>(size_t j)", "auto read=[&]<int operand,bool high=false>(size_t j)")
    c = once(c, "return evaluate_words<operand>(words);", "return evaluate_words<operand,high>(words);")
    c = once(c, "    const vpoint fold_root{vz+sr,vz+si};\n", "")
    c = once(c, "read.template operator()<0>(h+i)", "read.template operator()<0,true>(h+i)")
    c = once(c, "        l.at(i)={r*rw.at(i),t*rw.at(h+i)};\n        v=v*fold_root;",
             "        auto weight_real=rw.at(i);\n        l.at(i)={r*weight_real,t*weight_real};")
    c = once(c, """        auto one=[&](size_t j){return read.template operator()<operand>(j).first*rw.at(j);};
        for(size_t i=0;i<h;i+=flen)out.at(i)={one(i),one(h+i)};""",
             """        for(size_t i=0;i<h;i+=flen) {
            auto weight=rw.at(i);
            out.at(i)={read.template operator()<operand>(i).first*weight,read.template operator()<operand,true>(h+i).first*weight};
        }""")
    c = once(c, "        const vpoint s{vz+sr,vz+si};\n", "")
    c = once(c, "v=read.template operator()<operand>(h+i).second*s;", "v=read.template operator()<operand,true>(h+i).second;")
    store(base.replace("regular-cubic", "regular-half-cubic"), head + c)
