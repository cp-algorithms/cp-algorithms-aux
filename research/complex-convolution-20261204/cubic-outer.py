"""Fuse the first input and last output radix-four levels of the packed cubic FFT."""
from prepare import here,work,store
from quarters import once

s=(work/"billion-packed-cubic.cpp").read_text()
quadratic=(work/"regular-outer-tile.cpp").read_text()
start=quadratic.index("        void middle_children(")
end=quadratic.index("        static constexpr size_t pre_evals",start)
cut=s.index("template<int Phase> struct phasevector")
mark="        static constexpr size_t pre_evals"
s=s[:cut]+once(s[cut:],mark,quadratic[start:end]+mark)
tile=(here/"boundary-tile.hpp").read_text().split("template<uint32_t p> void fused(",1)[0]
mark="template<class Words> bool multiply(Words& a,Words const& b) {\n    size_t n=a.size(),h=n/2;"
at=s.index(mark,s.index("namespace cubic_fft {"))
s=s[:at]+tile+"""
template<int phase> void fill_outer(phasevector<phase>& out,size_t h,auto&& input) {
    size_t g=h/4;
    for(size_t i=0;i<g;i+=8) {
        tile v;
        for(size_t q=0;q<4;++q)for(size_t j=0;j<2;++j)v[q][j]=input(i+q*g+j*flen);
        put<phase>(out.r,i,g,v);
    }
}
"""+s[at:]
mark="    // The tentative output first holds"
s=once(s,mark,"    if(std::countr_zero(h)&1)return false;\n"+mark)
s=once(s,"        for(size_t i=0;i<h;i+=flen)out.at(i)={one(i),one(h+i)};",
       "        fill_outer(out,h,[&](size_t k){return vpoint{one(k),one(h+k)};});")
s=once(s,"auto product=[](auto& left,auto& right) {left.forward();right.forward();left.multiply(right);};",
       "auto product=[](auto& left,auto& right) {left.middle_children(right);};")
old="""        for(size_t i=0;i<h;i+=flen) {
            auto u=read(i),v=read(h+i)*s;
            auto scale=cw.at(i);
            if constexpr(sign==1)out.at(i)=(u+v)*scale;
            else out.at(i)=(u-v)*scale;
        }"""
new="""        fill_outer(out,h,[&](size_t i) {
            auto u=read(i),v=read(h+i)*s;
            auto scale=cw.at(i);
            if constexpr(sign==1)return (u+v)*scale;
            else return (u-v)*scale;
        });"""
s=once(s,old,new)
marker="    weights ir(n,-log_real),ic(n,-log_complex);"
separate="""    auto last=[&]<int phase>(phasevector<phase>& buffer) {
        size_t g=h/4;
        for(size_t i=0;i<g;i+=8) {
            auto values=take<phase>(buffer.r,i,g);
            for(size_t q=0;q<4;++q)for(size_t j=0;j<2;++j)
                buffer.at(i+q*g+j*flen)=values[q][j];
        }
    };
    last(l);last(x);last(z);
"""
store("billion-packed-outer-input",once(s,marker,separate+marker))
start=s.index("    for(size_t i=0;i<h;i+=8) {",s.index(marker))
end=s.index("    answer.resize(2*n-1);",start)
loop=s[start:end]
loop=once(loop,"    for(size_t i=0;i<h;i+=8) {","""    const size_t g=h/4;
    for(size_t start=0;start<g;start+=8) {
        auto rt=take<2>(l.r,start,g),pt=take<8>(x.r,start,g),mt=take<9>(z.r,start,g);
        for(size_t part=0;part<4;++part) {
        const size_t i=start+part*g;""")
loop=once(loop,"auto f=l.at(k),u=x.at(k),v=z.at(k);","auto f=rt[part][lane],u=pt[part][lane],v=mt[part][lane];")
store("billion-packed-outer-both",s[:start]+loop+"    }\n"+s[end:])
