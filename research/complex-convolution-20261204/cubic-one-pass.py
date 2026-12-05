"""Form both complex inputs for one operand while the fourth buffer is free."""
from prepare import here, store
from quarters import once

base = (here / "billion-packed-cubic.cpp").read_text()
def one_pass(s):
    s = once(s,"auto complex_fill=[&]<int operand,int sign>(auto& out) {",
             "auto complex_fill=[&]<int operand,int sign>(auto& plus, auto& minus) {")
    s = once(s,"if constexpr(sign==1)out.at(i)=(u+v)*scale;\n            else out.at(i)=(u-v)*scale;",
             "if constexpr(sign>=0)plus.at(i)=(u+v)*scale;\n            if constexpr(sign<=0)minus.at(i)=(u-v)*scale;")
    a=s.index("    complex_fill.template operator()<0,1>(x);")
    b=s.index("    product(z,w);",a)
    return s[:a]+"""    complex_fill.template operator()<0,0>(x,z);
    complex_fill.template operator()<1,1>(y,w);
    product(x,y);
    y.r.swap(w.r);
    complex_fill.template operator()<1,-1>(y,w);
"""+s[b:]

def rotate(s):
    a=s.index("        auto read=[&](size_t j) {",s.index("auto complex_fill="))
    b=s.index("            auto scale=cw.at(i);",a)
    s=s[:a]+"""        auto read=[&]<bool high>(size_t j) {
            u32x4 bits;
            std::memcpy(&bits,answer.data()+operand*n+j,sizeof(bits));
            auto d=unpack_plane(bits);
            auto l=__builtin_convertvector(d.l,vftype), h=__builtin_convertvector(d.h,vftype);
            auto basis=[](int column, int component) {
                constexpr auto& v=plane_basis[operand];
                if constexpr(high) {
                    return component==1 ? sr*v[column][1]-si*v[column][2]
                                        : si*v[column][1]+sr*v[column][2];
                }
                return v[column][component];
            };
            return vpoint{l*basis(0,1)+h*basis(1,1), l*basis(0,2)+h*basis(1,2)};
        };
        for(size_t i=0;i<h;i+=flen) {
            auto u=read.template operator()<false>(i),v=read.template operator()<true>(h+i);
"""+s[b:]
    s=once(s,"    const vpoint invs{vz+isr,vz+isi};\n    auto coordinates=[](vftype r,vpoint c) {",
           "    auto coordinates=[]<bool high>(vftype r,vpoint c) {")
    s=once(s,"for(size_t j=0;j<3;++j) raw[j]=r*interp[j][0]+real(c)*interp[j][1]+imag(c)*interp[j][2];",
           """for(size_t j=0;j<3;++j) {
            double a=interp[j][1],b=interp[j][2];
            if constexpr(high) {a=isr*interp[j][1]+isi*interp[j][2]; b=isr*interp[j][2]-isi*interp[j][1];}
            raw[j]=r*interp[j][0]+real(c)*a+imag(c)*b;
        }""")
    s=once(s,"low[lane]=coordinates(","low[lane]=coordinates.template operator()<false>(")
    s=once(s,"high[lane]=coordinates(","high[lane]=coordinates.template operator()<true>(")
    return once(s,"((u-v)*weight)*invs);","(u-v)*weight);")

store("billion-packed-one-pass",one_pass(base))
store("billion-packed-rotated",rotate(base))
store("billion-packed-one-pass-rotated",rotate(one_pass(base)))
