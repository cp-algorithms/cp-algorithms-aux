"""Store the four groups of lifted input digits in the unused negative spectrum."""
from prepare import here, store
from quarters import once

base = (here / "billion-packed-cubic.cpp").read_text()
start = base.index("    // The tentative output first holds one packed pair")
end = base.index("    weights ir(n,-log_real)", start)
program = base[:start] + """    phasevector<2> l(0),m(0);
    phasevector<8> x(0),y(0);
    phasevector<9> z(0),w(0);
    l.r.resize(h/flen);m.r.resize(h/flen);z.r.resize(h/flen);
    weights rw(n,log_real),cw(n,log_complex);
    // Four packed words from each half of each operand fit in one complex vector.
    // z becomes the negative spectrum once its final reader consumes the tile.
    using tile=std::array<u32x4,4>;
    static_assert(sizeof(tile)==sizeof(vpoint) && std::is_trivially_copyable_v<vpoint>);
    for(size_t i=0;i<h;i+=flen) {
        tile packed;
        auto lift=[&]<int operand>(size_t half,auto const& input) {
            size_t j=i+half*h;
            u32x4 words;
            std::memcpy(&words,input.data()+j,sizeof(words));
            auto d=plane_lift<operand>(words);
            packed[2*operand+half]=pack_plane(d);
            return plane_values<operand>(d).first*rw.at(j);
        };
        l.at(i)={lift.template operator()<0>(0,a),lift.template operator()<0>(1,a)};
        m.at(i)={lift.template operator()<1>(0,b),lift.template operator()<1>(1,b)};
        std::memcpy(&z.at(i),&packed,sizeof(packed));
    }
    auto product=[](auto& left,auto& right) {left.forward();right.forward();left.multiply(right);};
    product(l,m);
    x.r.resize(h/flen);m.r.swap(y.r);
    auto fill=[&]<int sign>(auto& left,auto& right) {
        const vpoint root{vz+sr,vz+si};
        for(size_t i=0;i<h;i+=flen) {
            tile packed;
            std::memcpy(&packed,&z.at(i),sizeof(packed));
            auto weight=cw.at(i);
            auto lift=[&]<int operand>() {
                auto u=plane_values<operand>(unpack_plane(packed[2*operand])).second;
                auto v=plane_values<operand>(unpack_plane(packed[2*operand+1])).second*root;
                if constexpr(sign>0)return (u+v)*weight;
                else return (u-v)*weight;
            };
            left.at(i)=lift.template operator()<0>();
            right.at(i)=lift.template operator()<1>();
        }
    };
    fill.template operator()<1>(x,y);product(x,y);
    y.r.swap(w.r);
    fill.template operator()<-1>(z,w);product(z,w);
    spectrum_vector{}.swap(w.r);
    Words answer(2*n);
""" + base[end:]
store("billion-digit-tiles",program)

# The last right-hand spectrum can preserve the original input for verification
# and fallback. The original a already reserved space for the entire result.
def reuse_right(program):
    program = once(program, """    spectrum_vector{}.swap(w.r);
    Words answer(2*n);""", """    auto input_copy=std::as_writable_bytes(std::span(w.r)).first(n*sizeof(uint32_t));
    std::memcpy(input_copy.data(),a.data(),input_copy.size());
    a.resize(2*n);
    auto& answer=a;""")
    program = once(program, """    if(!product_check::certified(a,b,answer)) return false;
    a.swap(answer);return true;""", """    if(product_check::certified(input_copy,b,answer))return true;
    a.resize(n);
    std::memcpy(a.data(),input_copy.data(),input_copy.size());
    return false;""")
    begin = program.index("std::array<remainder,4> fold_four(")
    end = program.index("bool agrees(",begin)
    part = program[begin:end].replace("input.size()","length").replace("input.data()+k","bytes.data()+k*sizeof(uint32_t)")
    part = once(part,"    using wide=simd<uint64_t,4>;", """    const auto bytes=std::as_bytes(std::span(input));
    const size_t length=bytes.size()/sizeof(uint32_t);
    using wide=simd<uint64_t,4>;""")
    program = program[:begin]+part+program[end:]
    return once(program, "    if(c.size()!=a.size()+b.size()-1) return false;",
                "    if(c.size()!=std::as_bytes(std::span(a)).size()/sizeof(uint32_t)+b.size()-1) return false;")
store("billion-digit-tiles-inplace",reuse_right(program))
store("billion-low-words-inplace",reuse_right((here/"billion-low-words.cpp").read_text()))
