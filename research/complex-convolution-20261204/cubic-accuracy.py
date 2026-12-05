"""Measure full-point leaves and a normalization that removes both floating quotient roundings."""
import json
from prepare import here,work,store
from quarters import once

base=(work/"billion-cubic-control.cpp").read_text()
plan=json.loads((here/"small-cubic-plans.json").read_bytes())[0]
assert plan["poly"]==[1,0,1]
p=1000000007
mark="template<int operand>\nstd::pair<vftype,vpoint> lift("
helper="""template<class FFT> void full_points(FFT& a,FFT& b) {
    a.template fft<false>();b.template fft<false>();
    for(size_t i=0;i<a.r.size();++i) a.r[i]=(a.r[i]*b.r[i])*(vz+0.25);
    a.template ifft<false,false>();
}
"""
def full(s,r,c):
    s=once(s,mark,helper+mark)
    if r:s=once(s,"    l.forward();m.forward();l.multiply(m);","    full_points(l,m);")
    if c:s=once(s,"    x.forward();y.forward();x.multiply(y);","    full_points(x,y);")
    return s

def normalized(s):
    a,b=plan["pair"]
    factor=a["k"][0]*b["k"][0]%p
    ratio=[x["k"][1]*pow(x["k"][0],-1,p)%p for x in [a,b]]
    lhs="constexpr uint32_t projection[2][3]="
    begin=s.index(lhs);end=s.index(";",begin)
    old=s[begin+len(lhs):end]
    coeff=json.loads(old.replace("{","[").replace("}","]"))
    new=json.dumps([[k*factor%p for k in row]for row in coeff]).replace("[","{").replace("]","}")
    s=s[:begin+len(lhs)]+new+s[end:]
    start=s.index(mark);end=s.index("template<class Words> bool multiply(",start)
    funcs="""template<int operand>
void fill(auto const& a,phasevector<2>& real_fft,phasevector<7>& complex_fft,
          weights const& real_weights,weights const& complex_weights) {
    size_t n=a.size(),half=n/2;
    real_fft.r.resize(half/flen);complex_fft.r.resize(n/flen);
    constexpr uint32_t ratio[2]=RATIOS;
    auto load_pair=[&](size_t k) {
        u32x8 x;std::memcpy(&x,a.data()+k,sizeof(x));
        auto y=F::mul(x,ratio[operand]);
        return std::array{simd<int32_t,8>(x-u32x8((x>p/2)&p)),simd<int32_t,8>(y-u32x8((y>p/2)&p))};
    };
    auto embed_four=[&]<int high>(auto const& buf) {
        auto extract=[](auto v) {
            if constexpr(high) return __builtin_convertvector(__builtin_shufflevector(v,v,4,5,6,7),vftype);
            else return __builtin_convertvector(__builtin_shufflevector(v,v,0,1,2,3),vftype);
        };
        auto a=extract(buf[0]),b=extract(buf[1]);
        auto lane=[&](int i){return a*embed[operand][0][i]+b*embed[operand][1][i];};
        return std::pair{lane(0),vpoint{lane(1),lane(2)}};
    };
    for(size_t i=0;i<half;i+=8) {
        auto low=load_pair(i),high=load_pair(half+i);
        auto write=[&]<int upper>() {
            size_t k=i+upper*flen;
            auto [rl,cl]=embed_four.template operator()<upper>(low);
            auto [rh,ch]=embed_four.template operator()<upper>(high);
            real_fft.at(k)={rl*real_weights.at(k),rh*real_weights.at(half+k)};
            complex_fft.at(k)=cl*complex_weights.at(k);
            complex_fft.at(half+k)=ch*complex_weights.at(half+k);
        };
        write.template operator()<0>();write.template operator()<1>();
    }
}
""".replace("RATIOS","{"+",".join(map(str,ratio))+"}")
    return s[:start]+funcs+s[end:]

for label,rf,cf in [("direct",False,False),("full-real",True,False),("full-complex",False,True),("full",True,True)]:
    s=full(base,rf,cf)
    if rf or cf:store("billion-cubic-"+label,s)
    store("billion-cubic-scaled-"+label,normalized(s))
