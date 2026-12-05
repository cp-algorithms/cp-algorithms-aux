"""Evaluate at ±1 and ±sqrt(-5)/d so all four short products project separately."""
import runpy
from prepare import work,here,store
from quarters import once
release=runpy.run_path(str(here/"contest-build.py"))["release"]
s=release((work/"billion-packed.cpp").read_text(),1000000007)
marker="namespace packed_fft {"
head,kernel=s.split(marker)
driver=kernel[kernel.index("\nbool dense_words("):]
kernel=kernel[:kernel.index("\nbool dense_words(")]
weights=(here/"cubic-fft.hpp").read_text()
weights=weights[weights.index("struct weights {"):weights.index("template<int operand>")]

def axes(d):
    p=1000000007;root=525151758
    code=kernel
    i=code.index("        constexpr double sign=phase==2 ? 1. : -1.;")
    j=code.index("\n    }",i)
    code=code[:i]+f"""        constexpr int sign=phase==2 ? 1 : -1;
        return {{as_double<hi>({d}*u.re-sign*5*v.im),
                as_double<hi>({d}*u.im+sign*v.re)*scale}};"""+code[j:]
    code=once(code,"// Both parsed word arrays are consumed.",weights+"\n// Both parsed word arrays are consumed.")
    mark="    a.resize(n); b.resize(2*h);"
    code=once(code,mark,f"    weights fw(h,std::log(std::sqrt(5.)/{d})),bw(h,-std::log(std::sqrt(5.)/{d}));\n"+mark)
    mark="        store_fold<p,phase>(y,i,decode<p>(load(b,i)),decode<p>(load(b,h+i)));"
    code=once(code,mark,mark+"""
        if constexpr(phase==2 || phase==6) for(size_t j=0;j<2;++j) {
            auto weight=fw.at(i+j*flen);
            x[i/flen+j]=x[i/flen+j]*weight;y[i/flen+j]=y[i/flen+j]*weight;
        }""")
    mark="    multiply_quarter<2>(x,y);"
    i=code.index(mark);j=code.index("    a.resize(need);",i)
    c1=pow(2*d**3,-1,p);c2=pow(2*d*d*root%p,-1,p);cf=d*d*pow(d*d+5,-1,p)%p
    code=code[:i]+f"""    auto weighted=[&](size_t k){{return x[k]*(bw.at(k*flen)*(scale*{d}.));}};
    multiply_quarter<2>(x,y);
    for(size_t i=0;i<h;i+=8) {{
        auto pos=project(weighted,i/flen);
        next.template operator()<6>(i);save(b,i,pos);
    }}
    multiply_quarter<6>(x,y);
    for(size_t i=0;i<h;i+=8) {{
        auto e=load(a,2*h+i),o=load(a,3*h+i),pos=load(b,i),neg=project(weighted,i/flen);
        auto et=A::mul(A::add(pos,neg),{c1}u),ot=A::mul(A::sub(pos,neg),{c2}u);
        auto c2=A::mul(A::sub(e,et),{cf}u),c3=A::mul(A::sub(o,ot),{cf}u);
        save(a,i,A::sub(e,c2));save(a,h+i,A::sub(o,c3));save(a,2*h+i,c2);save(a,3*h+i,c3);
    }}
"""+code[j:]
    return head+marker+code+driver

for d in (1,2):store(f"billion-ring-axes-{d}",axes(d))
