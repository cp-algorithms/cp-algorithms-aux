    // The tentative output first holds one packed pair per input coefficient.
    // Both original operands are still available for verification and fallback.
    Words answer(2*n);
    phasevector<2> l(0),m(0);
    l.r.resize(h/flen);m.r.resize(h/flen);
    weights rw(n,log_real),cw(n,log_complex);
    auto real_fill=[&]<int operand>(auto const& input,auto& out) {
        auto one=[&](size_t j) {
            u32x4 w;std::memcpy(&w,input.data()+j,sizeof(w));
            auto d=plane_lift<operand>(w);
            w=pack_plane(d);
            std::memcpy(answer.data()+operand*n+j,&w,sizeof(w));
            return plane_values<operand>(d).first*rw.at(j);
        };
        for(size_t i=0;i<h;i+=flen)out.at(i)={one(i),one(h+i)};
    };
    real_fill.template operator()<0>(a,l);
    real_fill.template operator()<1>(b,m);
    auto product=[](auto& left,auto& right) {left.forward();right.forward();left.multiply(right);};
    product(l,m);
    phasevector<8> x(0),y(0);
    phasevector<9> z(0),w(0);
    x.r.resize(h/flen);z.r.resize(h/flen);m.r.swap(y.r);
    auto cmplx_fill=[&]<int operand,int sign>(auto& out,auto& other) {
        auto read=[&](size_t j) {
            u32x4 bits;std::memcpy(&bits,answer.data()+operand*n+j,sizeof(bits));
            return plane_values<operand>(unpack_plane(bits)).second;
        };
        const vpoint s{vz+sr,vz+si};
        for(size_t i=0;i<h;i+=flen) {
            auto u=read(i),v=read(h+i)*s;
            auto scale=cw.at(i);
            if constexpr(sign>=0)out.at(i)=(u+v)*scale;
            if constexpr(sign<=0)other.at(i)=(u-v)*scale;
        }
    };
    if constexpr(FIVE_SPECTRA) {
        w.r.resize(h/flen);
        cmplx_fill.template operator()<0,0>(x,z);
        cmplx_fill.template operator()<1,0>(y,w);
        product(x,y);product(z,w);
    } else {
        cmplx_fill.template operator()<0,1>(x,z);
        cmplx_fill.template operator()<1,1>(y,w);
        product(x,y);y.r.swap(w.r);
        cmplx_fill.template operator()<0,-1>(x,z);
        cmplx_fill.template operator()<1,-1>(y,w);
        product(z,w);
    }
