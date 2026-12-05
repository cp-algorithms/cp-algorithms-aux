        // Compute the four child products before inverting their parent's
        // butterfly. At a leaf the ordinary 16-point product handles a tile.
        template<size_t leaf,bool joint>
        void recursive_product(phasevector& b) {
            size_t n=size();
            if (n<leaf || (std::countr_zero(n)&1)) {
                forward(); b.forward(); multiply(b); return;
            }
            prepare_roots(n/16);
            auto subtree=[&](auto&& self,size_t offset,size_t len)->void {
                if (len<=leaf) {
                    transform<false,0,leaf,-1,true>(n,false,offset,len);
                    b.template transform<false,0,leaf,-1,true>(n,false,offset,len);
                    dot_fused16<0>(b,offset,len);
                    transform<true,0,leaf,-1,true>(n,false,offset,len);
                    return;
                }
                size_t step=len/4;
                vpoint v1{},v2{},v3{};
                if constexpr (joint) {
                    auto w=roots[5+std::countr_zero(n)-std::countr_zero(len)]*eval_point(4*(offset/len));
                    v1={vz+real(w),vz+imag(w)};v2=v1*v1;v3=v1*v2;
                }
                auto butterfly=[&]<bool inverse>(phasevector& values) {
                    if constexpr (!joint) {
                        values.template transform<inverse,0,0,1,true>(n,false,offset,len);
                    } else {
                        for(size_t i=offset;i<offset+step;i+=flen) {
                            auto& a0=values.at(i);auto& a1=values.at(i+step);
                            auto& a2=values.at(i+2*step);auto& a3=values.at(i+3*step);
                            auto A=a0,B=a1,C=a2,D=a3;
                            if constexpr (inverse) {
                                auto ac=A+B, bd=C+D, am=A-B, bm=vi(C-D);
                                a0=ac+bd;a2=(ac-bd)*conj(v2);
                                a1=(am-bm)*conj(v1);a3=(am+bm)*conj(v3);
                            } else {
                                B=B*v1;C=C*v2;D=D*v3;
                                auto ac=A+C,bd=B+D,am=A-C,bm=vi(B-D);
                                a0=ac+bd;a1=ac-bd;a2=am+bm;a3=am-bm;
                            }
                        }
                    }
                };
                butterfly.template operator()<false>(*this);
                butterfly.template operator()<false>(b);
                for (size_t k=0;k<4;++k) self(self,offset+k*step,step);
                butterfly.template operator()<true>(*this);
            };
            subtree(subtree,0,n);
        }
