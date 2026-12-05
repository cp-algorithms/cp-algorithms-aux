"""Use the space freed by four packed input groups for the real FFT result."""
from prepare import here, store
from quarters import once

source = (here / "billion-packed-cubic.cpp").read_text()
source = once(source, "x.r.resize(h/flen);z.r.resize(h/flen);m.r.swap(y.r);",
              "x.r.resize(h/flen);m.r.swap(y.r);")
start = source.index("    product(x,y);y.r.swap(w.r);")
end = source.index("    product(z,w);", start)
source = source[:start] + """    product(x,y);
    l.r.swap(z.r);
    y.r.swap(w.r);
    const vpoint fold_weight{vz+sr,vz+si};
    for(size_t i=0;i<h;i+=8) {
        auto negative_input=[&]<int operand>(size_t k) {
            auto component=[&](size_t j) {
                u32x4 bits;
                std::memcpy(&bits,answer.data()+operand*n+j,sizeof(bits));
                return plane_values<operand>(unpack_plane(bits)).second;
            };
            return (component(k)-component(h+k)*fold_weight)*cw.at(k);
        };
        // These four packed input groups have no remaining readers.
        auto left0=negative_input.template operator()<0>(i);
        auto left1=negative_input.template operator()<0>(i+flen);
        auto right0=negative_input.template operator()<1>(i);
        auto right1=negative_input.template operator()<1>(i+flen);
        auto preserve=[&](size_t k,vftype values) {
            std::memcpy(answer.data()+k,&values,sizeof(values));
        };
        auto first=z.at(i),second=z.at(i+flen);
        preserve(i,real(first));preserve(h+i,imag(first));
        preserve(n+i,real(second));preserve(n+h+i,imag(second));
        z.at(i)=left0;z.at(i+flen)=left1;
        w.at(i)=right0;w.at(i+flen)=right1;
    }
""" + source[end:]
source = once(source, "auto f=l.at(k),u=x.at(k),v=z.at(k);", """auto restore=[&](size_t j) {
                vftype values;
                std::memcpy(&values,answer.data()+j,sizeof(values));
                return values;
            };
            size_t offset=lane*n+i;
            vpoint f{restore(offset),restore(h+offset)};
            auto u=x.at(k),v=z.at(k);""")
store("billion-packed-cubic-three",source)
