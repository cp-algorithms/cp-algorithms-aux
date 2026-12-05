"""Test the existing geometric field substitution on the three-product cubic lift."""
from prepare import here,work,store
from quarters import once

prior=here.parent/"complex-convolution-20261202/goal-22ms/real-radix/verified/fft.hpp"
text=prior.read_text()
powers=text[text.index("template<bool enabled> struct powers"):text.index("template<bool twist>\nvoid fill")]
powers=powers.replace("prime","p").replace("arithmetic::","F::")
name="billion-cubic-split-verified-batched"
s=(work/(name+".cpp")).read_text()
mark="template<int operand>\nvoid fill_split("
s=once(s,mark,powers+mark)
s=once(s,"weights const& rw,weights const& cw) {","weights const& rw,weights const& cw,uint32_t ratio) {")
i=s.index("    for(size_t i=0;i<h;i+=flen) {",s.index(mark))
j=s.index("\n}",i)
s=s[:i]+"""    powers<true> lower(ratio),upper(ratio,F::power(ratio,h));
    for(size_t i=0;i<h;i+=8) {
        auto low=lower.apply(load(a,i)),high=upper.apply(load(a,h+i));
        auto put=[&]<int half>() {
            auto slice=[](u32x8 v) {
                if constexpr(half==0)return __builtin_shufflevector(v,v,0,1,2,3);
                else return __builtin_shufflevector(v,v,4,5,6,7);
            };
            size_t k=i+half*flen;
            auto [u,z]=lift<operand>(slice(low));auto [v,w]=lift<operand>(slice(high));
            real_fft.at(k)={u*rw.at(k),v*rw.at(h+k)};
            auto scale=cw.at(k);w=w*s;
            plus.at(k)=(z+w)*scale;minus.at(k)=(z-w)*scale;
        };
        put.template operator()<0>();put.template operator()<1>();
    }"""+s[j:]
s=once(s,"    fill_split<0>(a,l,x,z,rw,cw);fill_split<1>(b,m,y,w,rw,cw);","""    const uint32_t ratio=2+cp_algo::random::rng()%(p-3),inv=F::power(ratio,p-2);
    fill_split<0>(a,l,x,z,rw,cw,ratio);fill_split<1>(b,m,y,w,rw,cw,ratio);""")
mark="    const vpoint invs{vz+isr,vz+isi};"
s=once(s,mark,mark+"""
    auto step=F::power(inv,h);
    powers<true> untwist[4]{{inv},{inv,step},{inv,F::power(step,2)},{inv,F::power(step,3)}};""")
s=once(s,"auto save_pair=[&](size_t k,auto const& values)", "auto save_pair=[&](size_t k,size_t half,auto const& values)")
s=once(s,"save(answer,k,project_three<0>(joined));save(answer,n+k,project_three<1>(joined));",
         "save(answer,k,untwist[half].apply(project_three<0>(joined)));save(answer,n+k,untwist[half+2].apply(project_three<1>(joined)));")
s=once(s,"save_pair(i,low);save_pair(h+i,high);","save_pair(i,0,low);save_pair(h+i,1,high);")
store("billion-cubic-geometric-verified",s)
store("billion-cubic-geometric-control",once(s,"if(!product_check::certified(a,b,answer)) return false;",""))
