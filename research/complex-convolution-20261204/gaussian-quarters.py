"""Delay all four CRT divisions until after assembling the integer numerators."""
from prepare import here,work,store
from quarters import once

base=(here/"regular-bounded-packed.cpp").read_text()
short=(work/"regular-short-gaussian-8192.cpp").read_text()
def lazy(s):
    a=s.index("    multiply_quarter<4>(x,y);",s.index("namespace packed_fft {"))
    b=s.index("    a.resize(need);",a)
    body=s[a:b]
    body=once(body,"save(a,2*h+i,A::half(A::add(plus,minus)));","save(a,2*h+i,plus+minus);")
    body=once(body,"save(a,3*h+i,A::half(A::sub(plus,minus)));","save(a,3*h+i,plus+p-minus);")
    k=body.index("    spectrum_vector saved;")
    body=body[:k]+"""    static_assert(p==998244353 && p%4==1 && 4ull*p<=(1ull<<32));
    for (size_t i=0;i<h;i+=8) {
        auto at_i=project(plain,i/flen);
        next.template operator()<6>(i);
        save(b,i,at_i);
    }
    multiply_quarter<6>(x,y);
    // For v<4p and p=1 (mod 4), (v - (v%4)*p)/4 is in (-p,p).
    auto fourth=[](u32x8 v) {
        auto r=(v>>2)-(v&3)*(p/4);
        return r+(u32x8(lanes(r)<0)&p);
    };
    constexpr uint32_t inv_i=p-911660635;
    for (size_t i=0;i<h;i+=8) {
        auto e=load(a,2*h+i),o=load(a,3*h+i);
        auto plus=load(b,i),minus=project(plain,i/flen);
        auto s=plus+minus,t=A::mul(plus+p-minus,inv_i);
        save(a,i,fourth(e+s));save(a,2*h+i,fourth(e+2*p-s));
        save(a,h+i,fourth(o+t));save(a,3*h+i,fourth(o+p-t));
    }
"""
    return s[:a]+body+s[b:]

def cache_minus(s):
    a=s.index("    auto next=[&]<int phase>",s.index("namespace packed_fft {"))
    b=s.index("    auto project=",a)
    s=s[:a]+"""    auto next=[&]<int phase>(size_t i) {
        auto operand=[&](auto& input,auto& out) {
            if constexpr(phase==6) {
                auto re=lanes(load(input,i)),im=lanes(load(input,h+i));
                out[i/flen]={as_double<0>(re),as_double<0>(im)};
                out[i/flen+1]={as_double<1>(re),as_double<1>(im)};
            } else {
                auto u=decode<p>(load(input,i)),v=decode<p>(load(input,h+i));
                store_fold<p,phase>(out,i,u,v);
                if constexpr(phase==2) {
                    save(input,i,u32x8(u.re+v.im));
                    save(input,h+i,u32x8(u.im-v.re));
                }
            }
        };
        operand(a,x);operand(b,y);
    };
"""+s[b:]
    return s

store("regular-lazy-four",lazy(base))
store("regular-minus-words",cache_minus(base))
store("regular-lazy-minus",cache_minus(lazy(base)))
store("regular-lazy-four-short",lazy(short))
