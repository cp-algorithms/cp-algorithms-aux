"""Port the Large kernel's common rotation factor to shorter general-phase products."""
from prepare import work,store
from quarters import once

for name in ("billion-bounded","regular-bounded-packed","billion-cubic-split-control","billion-real-forms-control",
             "regular-real-forms-control","billion-cubic-split-verified-batched"):
    base=(work/(name+".cpp")).read_text()
    is_cubic="cubic-split" in name
    is_real="real-forms" in name
    checked_cubic=name.endswith("verified-batched")
    if is_cubic and not checked_cubic: default="Phase==2 || Phase==8 || Phase==9"
    else:default="false"
    marker="template<int Phase> struct phasevector"
    head,tail=base.split(marker)
    if checked_cubic:tail=once(tail,"if(Phase==2 && length>=shear_min<fixed>)","if(length>=shear_min<fixed>)")
    a=tail.index("    private:\n        // The power of four")
    b=tail.index("                if(length>=shear_min<fixed>)",a)
    core=tail[a:b]
    core=once(core,"v1={vz+real(rt),inverse?vz-imag(rt):vz+imag(rt)};",
              "constexpr bool backward=inverse && !(center && shear);\n                        v1={vz+real(rt),backward?vz-imag(rt):vz+imag(rt)};")
    core=once(core,"if constexpr(inverse)v1=vi(v1);else v1=-vi(v1);",
              "if constexpr(backward)v1=vi(v1);else v1=-vi(v1);")
    mark="                        if constexpr(inverse) {\n                            o0[j]=(A+B)+(C+D);"
    for mode in ("paired","weighted"):
        if mode=="paired":
            odd="""auto u=rotate(A,conj(v1),-t1),v=rotate(C,v1,t1);
                                    auto U=u+v,V=u-v;
                                    o0[j]=U+E;o1[j]=U-E;o2[j]=V+F;o3[j]=V-F;"""
        else:
            odd="""auto S=A+C,T=A-C;
                                    auto U=S-vi(T)*t2,V=T-vi(S)*t2;
                                    auto P=U*real(v1)+E,Q=V*real(v1)+F;
                                    o0[j]=P;o1[j]=P-E*(vz+2.);o2[j]=Q;o3[j]=Q-F*(vz+2.);"""
        new="""                        if constexpr(center && shear) {
                            if constexpr(inverse) {
                                o0[j]=rotate((A+B)+(C+D),v2,t2);o2[j]=(A+B)-(C+D);
                                o1[j]=rotate((A-B)-vi(C-D),v1,t1);
                                o3[j]=rotate((A-B)+vi(C-D),conj(v1),-t1);
                            } else {
                                D=rotate(D,v2,t2);
                                auto E=B+D,F=vi(B-D);
                                ODD
                            }
                        } else if constexpr(inverse) {
                            o0[j]=(A+B)+(C+D);""".replace("ODD",odd)
        code=head+"template<int Phase,bool center=("+default+")> struct phasevector"+tail[:a]+once(core,mark,new)+tail[b:]
        if checked_cubic:
            i=code.index("namespace cubic_fft {")
            j=code.index("bool dense_words(",i)
            cubic=code[i:j]
            for k in (2,8,9):cubic=cubic.replace(f"phasevector<{k}>",f"phasevector<{k},true>")
            code=code[:i]+cubic+code[j:]
        elif is_real:
            i=code.index("namespace real_cubic {")
            code=code[:i]+code[i:].replace("phasevector<2>","phasevector<2,true>")
        elif not is_cubic:
            code=once(code,"phasevector<phase> x(0),y(0);","phasevector<phase,true> x(0),y(0);")
        store(name+"-center-"+mode,code)
