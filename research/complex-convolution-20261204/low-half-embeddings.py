"""Compose the two half-block rotations with the signed-word cubic embedding."""
from prepare import here, store
from quarters import once

source = (here / "billion-low-words.cpp").read_text()
start = source.index("namespace cubic_fft {")
end = source.index("bool dense_words(", start)
prefix, cubic, suffix = source[:start], source[start:end], source[end:]
rotation = cubic[cubic.index("constexpr double sr="):cubic.index("template<class Words> bool multiply(")]
cubic = once(cubic, rotation, "")
cubic = once(cubic, "template<int operand> auto evaluate_words(", rotation + "template<int operand, bool high> auto evaluate_words(")
cubic = once(cubic, """    auto value=[&](size_t j) {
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
cubic = once(cubic, "auto read=[&]<int operand>(size_t j)", "auto read=[&]<int operand,bool high=false>(size_t j)")
cubic = once(cubic, "return evaluate_words<operand>(words);", "return evaluate_words<operand,high>(words);")
cubic = once(cubic, "    const vpoint fold_root{vz+sr,vz+si};\n", "")
cubic = once(cubic, "read.template operator()<0>(h+i)", "read.template operator()<0,true>(h+i)")
cubic = once(cubic, "        l.at(i)={r*rw.at(i),t*rw.at(h+i)};\n        v=v*fold_root;",
             "        auto weight_real=rw.at(i);\n        l.at(i)={r*weight_real,t*weight_real};")
cubic = once(cubic, """    auto real_right=[&](size_t j){return read.template operator()<1>(j).first*rw.at(j);};
    for(size_t i=0;i<h;i+=flen)m.at(i)={real_right(i),real_right(h+i)};""", """    for(size_t i=0;i<h;i+=flen) {
        auto weight=rw.at(i);
        m.at(i)={read.template operator()<1>(i).first*weight,read.template operator()<1,true>(h+i).first*weight};
    }""")
cubic = once(cubic, "        const vpoint s{vz+sr,vz+si};\n", "")
cubic = once(cubic, "read.template operator()<1>(h+i).second*s", "read.template operator()<1,true>(h+i).second")
store("billion-half-embedding", prefix + cubic + suffix)

cubic = once(cubic, "    const vpoint invs{vz+isr,vz+isi};\n    auto coordinates=[](vftype r,vpoint c) {",
             "    auto coordinates=[]<bool high>(vftype r,vpoint c) {")
cubic = once(cubic, """        for(size_t j=0;j<3;++j) raw[j]=r*interp[j][0]+real(c)*interp[j][1]+imag(c)*interp[j][2];""",
             """        constexpr auto matrix = [] {
            std::array<std::array<double,3>,3> result{};
            for (size_t j=0;j<3;++j) {
                const auto& row=interp[j];
                if constexpr(high) result[j]={row[0]*std::exp(-log_real/2),isr*row[1]+isi*row[2],isr*row[2]-isi*row[1]};
                else result[j]={row[0],row[1],row[2]};
            }
            return result;
        }();
        for(size_t j=0;j<3;++j) raw[j]=r*matrix[j][0]+real(c)*matrix[j][1]+imag(c)*matrix[j][2];""")
cubic = once(cubic, "low[lane]=coordinates(", "low[lane]=coordinates.template operator()<false>(")
cubic = once(cubic, "high[lane]=coordinates(imag(f)*(ir.at(h+k)*scale),((u-v)*weight)*invs);",
             "high[lane]=coordinates.template operator()<true>(imag(f)*(ir.at(k)*scale),(u-v)*weight);")
cubic = once(cubic, "coarse(n/block)", "coarse(n/(2*block))")
store("billion-half-embedding-inverse", prefix + cubic + suffix)
raw = once(cubic, "    if(!product_check::certified(a,b,answer)) return false;", "")
store("billion-half-embedding-inverse-raw", prefix + raw + suffix)
