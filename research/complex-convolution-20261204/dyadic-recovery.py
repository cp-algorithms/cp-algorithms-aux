"""Prepare the three left inputs together and condition each rounding on recovered integers."""
import json
import mpmath as mp
from prepare import here, work, store
from quarters import once


def recovery(directions):
    mp.mp.dps=75
    roots=mp.polyroots([1,1,0,1]);r=next(t for t in roots if not mp.im(t))
    c=next(t for t in roots if mp.im(t)>0)
    model=mp.matrix([[1,r,r*r],[1,c.real,(c*c).real],[0,c.imag,(c*c).imag]])
    def amp(z):
        x=abs(z)
        return max(1,1/x)*(x*x-1)/(2*mp.log(x))
    a,b=directions
    rs=a["rms"][0]*b["rms"][0]*amp(r)
    cs=a["rms"][1]*b["rms"][1]*amp(c)/mp.sqrt(2)
    weights=mp.diag([1/rs**2,1/cs**2,1/cs**2])
    remaining=[0,1,2];known=[];lines=[]
    def fmt(x):return float(x).hex()
    while remaining:
        H=mp.matrix([[model[i,j] for j in remaining] for i in range(3)])
        cov=(H.T*weights*H)**-1
        i=min(range(len(remaining)),key=lambda j:cov[j,j]);j=remaining[i]
        row=(cov*H.T*weights)[i,:]
        if abs(row[0]+row[1])<mp.mpf("1e-50"):
            terms=[f"(r-real(c))*{fmt(row[0])}"]
        else:
            terms=[f"{x}*{fmt(row[k])}" for k,x in enumerate(("r","real(c)")) if abs(row[k])>mp.mpf("1e-50")]
        if abs(row[2])>mp.mpf("1e-50"):terms.append(f"imag(c)*{fmt(row[2])}")
        for k in known:
            scale=-(row*model[:,k])[0]
            if abs(scale)>mp.mpf("1e-50"):terms.append(f"raw[{k}]*{fmt(scale)}")
        lines.append(f"        raw[{j}]=round("+"+".join(terms)+");")
        print("  recover",j,"modeled sd",float(mp.sqrt(cov[i,i])),flush=True)
        known.append(j);remaining.remove(j)
    return "\n".join(lines)


for tag in ("billion","regular"):
    ds=next(r for r in json.loads((here/"dyadic-cubic-plans.json").read_bytes())[tag] if r["poly"]==[1,0,1])["two"]["pair"]
    base=(work/(tag+"-dyadic-direct.cpp")).read_text()
    start=base.index("    real_fill.template operator()<0>(l);",base.index("namespace cubic_fft {"))
    end=base.index("    auto ",base.index("m.r.swap(y.r);",start))
    left=base[:start]+"""    phasevector<8> x(0),y(0);
    phasevector<9> z(0),w(0);
    x.r.resize(h/flen);z.r.resize(h/flen);
    const vpoint fold_root{vz+sr,vz+si};
    for(size_t i=0;i<h;i+=flen) {
        auto [r,u]=read.template operator()<0>(i);
        auto [t,v]=read.template operator()<0>(h+i);
        l.at(i)={r*rw.at(i),t*rw.at(h+i)};
        v=v*fold_root;
        auto weight=cw.at(i);
        x.at(i)=(u+v)*weight;z.at(i)=(u-v)*weight;
    }
    real_fill.template operator()<1>(m);
    auto product=[](auto& a,auto& b){a.forward();b.forward();a.multiply(b);};
    product(l,m);m.r.swap(y.r);
"""+base[end:]
    if tag=="regular":
        pos=left.index("    if constexpr(false) {",left.index("    auto cmplx_fill="))
        end=left.index("    spectrum_vector{}.swap(w.r)",pos)
        left=left[:pos]+"""    cmplx_fill.template operator()<1,1>(y,w);
    product(x,y);y.r.swap(w.r);
    cmplx_fill.template operator()<1,-1>(y,w);product(z,w);
"""+left[end:]
    else:
        for phase,out in (("1","x"),("-1","z")):
            left=once(left,f"    complex_fill.template operator()<0,{phase}>({out});\n","")
    first="        for(size_t j=0;j<3;++j) raw[j]=r*interp[j][0]+real(c)*interp[j][1]+imag(c)*interp[j][2];"
    replacement=recovery(ds)
    for suffix,src in (("left",left),("conditional",once(left,first,replacement))):
        name=tag+"-dyadic-"+suffix
        store(name,src)
        store(name+"-raw",once(src,"    if(!product_check::certified(a,b,answer)) return false;",""))
