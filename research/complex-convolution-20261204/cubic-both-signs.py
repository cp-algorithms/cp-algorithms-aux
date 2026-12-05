"""Keep both signs from one read of each packed operand, using four FFT buffers."""
from prepare import here, store
from quarters import once

base=(here/"billion-packed-cubic.cpp").read_text()
a=base.index("    auto complex_fill=",base.index("namespace cubic_fft {"))
b=base.index("    weights ir(n,-log_real)",a)
loop="""    // The packed inputs and the real-branch result each occupy 2*n words.
    // Move a group of the real result there as soon as its four input groups
    // have supplied both signs. The old real buffer becomes the right minus input.
    l.r.swap(w.r);
    const vpoint fold_weight{vz+sr,vz+si};
    for(size_t i=0;i<h;i+=8) {
        auto both=[&]<int operand>(size_t k) {
            auto read=[&](size_t j) {
                u32x4 bits;
                std::memcpy(&bits,answer.data()+operand*n+j,sizeof(bits));
                return plane_values<operand>(unpack_plane(bits)).second;
            };
            auto low=read(k), high=read(h+k)*fold_weight;
            auto scale=cw.at(k);
            return std::pair{(low+high)*scale,(low-high)*scale};
        };
        auto a0=both.template operator()<0>(i),a1=both.template operator()<0>(i+flen);
        auto b0=both.template operator()<1>(i),b1=both.template operator()<1>(i+flen);
        auto keep=[&](size_t k,vftype group) {
            std::memcpy(answer.data()+k,&group,sizeof(group));
        };
        auto first=w.at(i),second=w.at(i+flen);
        keep(i,real(first));keep(h+i,imag(first));
        keep(n+i,real(second));keep(n+h+i,imag(second));
        x.at(i)=a0.first;z.at(i)=a0.second;y.at(i)=b0.first;w.at(i)=b0.second;
        x.at(i+flen)=a1.first;z.at(i+flen)=a1.second;y.at(i+flen)=b1.first;w.at(i+flen)=b1.second;
    }
    product(x,y);product(z,w);
"""
s=base[:a]+loop+base[b:]
s=once(s,"auto f=l.at(k),u=x.at(k),v=z.at(k);","""auto restore=[&](size_t j) {
                vftype values;
                std::memcpy(&values,answer.data()+j,sizeof(values));
                return values;
            };
            size_t offset=lane*n+i;
            vpoint f{restore(offset),restore(h+offset)};
            auto u=x.at(k),v=z.at(k);""")
store("billion-packed-both-signs",s)

# In a second schedule only the right packed plane is materialized.
# The three transforms of the left input can all be initialized together.
a=base.index("    real_fill.template operator()<0>(a,l);")
b=base.index("    auto complex_fill=",a)
head="""    phasevector<8> x(0),y(0);
    phasevector<9> z(0),w(0);
    x.r.resize(h/flen);z.r.resize(h/flen);
    const vpoint fold_weight{vz+sr,vz+si};
    for(size_t i=0;i<h;i+=flen) {
        auto evaluate=[&](size_t j) {
            u32x4 v;
            std::memcpy(&v,a.data()+j,sizeof(v));
            return plane_values<0>(plane_lift<0>(v));
        };
        auto [r,u]=evaluate(i);auto [t,v]=evaluate(i+h);
        l.at(i)={r*rw.at(i),t*rw.at(h+i)};
        v=v*fold_weight;
        x.at(i)=(u+v)*cw.at(i);z.at(i)=(u-v)*cw.at(i);
    }
    real_fill.template operator()<1>(b,m);
    auto product=[](auto& left,auto& right) {left.forward();right.forward();left.multiply(right);};
    product(l,m);m.r.swap(y.r);
"""
s=base[:a]+head+base[b:]
s=once(s,"    complex_fill.template operator()<0,1>(x);\n","")
s=once(s,"    complex_fill.template operator()<0,-1>(z);\n","")
store("billion-packed-left-once",s)
