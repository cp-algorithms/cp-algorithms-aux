"""Codex's phase-shifted radix-four butterflies (short-centered-butterfly.py) on the padded release."""

from prepare import here, store
from quarters import once

settings = (("billion-padded","billion-stacked-reuse-padded"),)
for tag,release in settings:
    src=(here/(release+".cpp")).read_text()
    start=src.index("template<int Phase> struct phasevector")
    end=src.index("namespace shallow {",start)
    p=src[start:end]
    p=once(p,"        void forward() {","        template<int center=0> void forward() {")
    p=once(p,"        void multiply(phasevector const& t) {","        template<int center=0> void multiply(phasevector const& t) {")
    for direction in ("true","false"):
        op="transform<"+direction+", 0, 0, -1, true>(n, false, offset, part);"
        p=once(p,op,op.replace("-1, true>","-1, true, false, center>"))
    p=once(p,"int top_fixed=-1,bool omit16=false,bool local=false>",
           "int top_fixed=-1,bool omit16=false,bool local=false,int center=0>")
    mark="                    if constexpr(shear && fixed==(1<<24)) {"
    p=once(p,mark,"""                    if constexpr(center) {
                        point e=k<pre_evals?evalp[k]:extra[k-pre_evals];
                        point w=roots[log_n+5-log_length]*e;
                        v1={vz+real(w),vz+imag(w)};
                        if constexpr(shear) if(k&1)v1=-vi(v1);
                        v2=v1*v1;
                        if constexpr(shear) {
                            t1=imag(v1)/(vz+1.0+real(v1));
                            t2=imag(v1)/real(v1);
                        }
                    } else """+mark.lstrip())
    mark="                        if constexpr(inverse) {\n                            o0[j]=(A+B)+(C+D);"
    p=once(p,mark,"""                        if constexpr(center && inverse) {
                            o0[j]=rotate((A+B)+(C+D),v2,t2);
                            o2[j]=(A+B)-(C+D);
                            o1[j]=rotate((A-B)-vi(C-D),v1,t1);
                            o3[j]=rotate((A-B)+vi(C-D),conj(v1),-t1);
                        } else if constexpr(center) {
                            D=rotate(D,v2,t2);
                            auto even=B+D,odd=vi(B-D);
                            vpoint u,v;
                            if constexpr(center==1) {
                                A=rotate(A,conj(v1),-t1);
                                C=rotate(C,v1,t1);
                                u=A+C; v=A-C;
                            } else {
                                // conj(w)*A +/- w*C using the same sine and cosine.
                                auto sum=A+C,diff=A-C;
                                u=sum*real(v1)-vi(diff)*imag(v1);
                                v=diff*real(v1)-vi(sum)*imag(v1);
                            }
                            o0[j]=u+even; o1[j]=u-even; o2[j]=v+odd; o3[j]=v-odd;
                        } else if constexpr(inverse) {
                            o0[j]=(A+B)+(C+D);""")
    src=src[:start]+p+src[end:]
    for mode in (1,2):
        if tag=="regular":  # padded 1e9+7 release uses the lambda form below
            marker="x.forward(); y.forward(); x.multiply(y);"
            use=f"x.template forward<{mode}>(); y.template forward<{mode}>(); x.template multiply<{mode}>(y);"
        else:
            marker="auto product=[](auto& a,auto& b){a.forward();b.forward();a.multiply(b);};"
            use=f"auto product=[](auto& a,auto& b){{a.template forward<{mode}>();b.template forward<{mode}>();a.template multiply<{mode}>(b);}};"
        variant=once(src,marker,use)
        store(tag+"-centered-butterfly-"+str(mode),variant)
