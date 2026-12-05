"""Keep the submitted plane and embeddings, replacing its input division with integer word products."""
import ast
import re
from prepare import here, work, store
from quarters import once

for tag,p,src in (("billion",1000000007,here/"billion-packed-cubic.cpp"),
                  ("regular",998244353,work/"regular-cubic-plane-four-batched.cpp")):
    base=src.read_text()
    start=base.index("namespace cubic_fft {")
    head,s=base[:start],base[start:]
    def read(name):
        line=next(l for l in s.splitlines() if l.startswith(name+"="))
        return ast.literal_eval(line.split("=",1)[1][:-1].replace("{","[").replace("}","]"))
    kernel=read("constexpr int plane_kernel[2][4]")
    quot=read("constexpr double quotients[2][2]")
    bits=read("constexpr int plane_bits")
    line=next(l for l in s.splitlines() if l.startswith("constexpr uint32_t projection[2][3]="))
    lhs,v=line.split("=")
    s=once(s,line,lhs+"="+re.sub(r"\d+",lambda m:str(int(m[0])*(1<<32)%p),v))
    marker="template<size_t j> u32x8 project_three("
    def instance(j):
        args=[p,*kernel[j],*map(int,quot[j]),bits]
        return 'word_plane<'+','.join(map(str,args))+'>(x)'
    body=(here/"word-plane.hpp").read_text()+f"""
template<int operand> auto word_digits(u32x8 x) {{
    if constexpr(operand==0)return {instance(0)};
    else return {instance(1)};
}}
"""
    s=once(s,marker,body+marker)
    a=s.index("        auto one=[&](size_t j)",s.index("    auto real_fill="))
    b=s.index("    };\n    real_fill.template operator()<0>",a)
    group="""        auto group=[&](size_t j) {
            auto [lo,hi]=word_digits<operand>(load(input,j));
            auto packed=(u32x8(lo)&((1u<<plane_bits)-1))|(u32x8(hi)<<plane_bits);
            save(answer,operand*n+j,packed);
            auto value=[&]<int half>() {
                auto part=[](auto v){return i32x4(__builtin_shufflevector(v,v,4*half,4*half+1,4*half+2,4*half+3));};
                return plane_values<operand>({part(lo),part(hi)}).first*rw.at(j+4*half);
            };
            return std::array{value.template operator()<0>(),value.template operator()<1>()};
        };
        for(size_t i=0;i<h;i+=8) {
            auto lo=group(i),hi=group(h+i);
            out.at(i)={lo[0],hi[0]};out.at(i+4)={lo[1],hi[1]};
        }
"""
    s=s[:a]+group+s[b:]
    for suffix in ("plain","conditional"):
        used=s
        if suffix=="conditional":
            # Use the same scalar noise model as the private power-of-two lift.
            previous=(work/(tag+"-dyadic-conditional.cpp")).read_text()
            q=previous.index("        std::array<vftype,3> raw;",previous.index("namespace cubic_fft {"))
            end=previous.index("        return std::array{centered::residue",q)
            a=used.index("        std::array<vftype,3> raw;")
            b=used.index("        return std::array{centered::residue",a)
            used=used[:a]+previous[q:end]+used[b:]
        name=tag+"-word-plane-"+suffix
        store(name,head+used)
        store(name+"-raw",head+once(used,"    if(!product_check::certified(a,b,answer)) return false;",""))
