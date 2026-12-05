"""Prove the signed-word bounds and exercise the release codec with real SIMD lifts."""
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
from measure import here, work, hash_file

cases=[("regular-bounded-packed",998244353,911660635,(31348,3943),(3943,-31348)),
       ("billion-packed",1000000007,525151758,(-14333,-18945),(54529,2306))]
records=[]
for name,p,r,u,v in cases:
    assert abs(u[0]*v[1]-u[1]*v[0])==p and all((x+r*y)%p==0 for x,y in (u,v))
    # The same noise is added to both quotient roundings. Their residual is
    # in [-1/2,1/2]^2 + [-1/2,1/2]*(1,1), up to evaluation rounding.
    # The exact quotient magnitude is at most max(|u_y|,|v_y|). Rounding
    # the reciprocal, multiplication and addition at double precision each
    # contributes less than one ulp at magnitude 2^16.
    eps=F(1,1<<30)
    assert 3*F(1,1<<(52-16))<eps
    def linear(x,y):
        if p==998244353:return (x+F(y,8),y)
        yy=y-F(3*x,8)
        return x+F(5,4)*yy,yy
    lu,lv=linear(*u),linear(*v)
    # Integer right shifts introduce at most one in the single shear. In the
    # two-shear case the second real-coordinate error is between -1 and 5/4.
    extra=(F(1),0) if p==998244353 else (F(5,4),F(1))
    bounds=[]
    for k in (0,1):
        a,b=lu[k],lv[k]
        bound=(abs(a)+abs(b)+abs(a+b))/2+eps*(abs(a)+abs(b))+extra[k]
        bounds.append(int(bound))
    assert max(bounds)<=32767
    source=work/(name+".cpp")
    probe=source.read_text().rsplit("int main() {",1)[0]+'''
int main() {
    using namespace packed_fft;
    constexpr uint32_t p=PRIME;
    using Q=quadratic<modint<p>>;
    Q::init();
    typename Q::lattice basis;
    uint64_t rng=123456789;
    auto next=[&]{rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng;};
    u64x4 state={next(),next(),next(),next()};
    std::array<uint32_t,8> in;
    int xr=0, yi=0;
    for (int j=0;j<(1<<18);++j) {
        for(auto& val : in) {
            uint32_t x=next()%p;
            if ((j&3)==0) {
                uint64_t g=std::abs((j&4)?Q::b:Q::b2);
                x=((2*(next()%g)+1)*p/(2*g)+p+(next()%7)-3)%p;
            }
            val=x;
        }
        auto z=lift<p>(in,0,state,basis);
        auto w=encode<p>(z);
        auto back=decode<p>(w);
        for(int k=0;k<8;++k) {
            if(z.re[k]!=back.re[k] || z.im[k]!=back.im[k]) return 1;
            int64_t residue=(z.re[k]+int64_t(Q::root)*z.im[k])%int64_t(p);
            if(uint32_t(residue<0?residue+p:residue)!=in[k]) return 2;
            xr=std::max(xr,std::abs(int(int16_t(w[k]))));
            yi=std::max(yi,std::abs(int(int16_t(w[k]>>16))));
        }
    }
    std::printf("%u %d %d %d\\n",Q::root,1<<21,xr,yi);
}
'''.replace("PRIME",str(p))
    cpp=work/(name+"-codec.cpp")
    if cpp.exists():assert cpp.read_text()==probe
    else:
        with cpp.open("x") as f:f.write(probe)
    exe=cpp.with_suffix("")
    subprocess.run(["g++-15","-std=c++23","-O2","-DEVAL","-DONLINE_JUDGE","-march=znver3",str(cpp),"-o",str(exe)],check=True)
    root,n,x,y=map(int,subprocess.check_output([exe],text=True).split())
    assert root==r and n==2**21 and x<=bounds[0] and y<=bounds[1]
    records.append(dict(name=name,source=hash_file(source),prime=p,root=root,bounds=bounds,
                        sampled=n,observed=[x,y],probe=hash_file(cpp)))
with (here/"shear-bounds.json").open("x") as f: json.dump(records,f,indent=2)
print(records)
