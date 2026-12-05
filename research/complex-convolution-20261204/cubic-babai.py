"""Measure the effect of using a two-dimensional nearest-plane lift for either operand."""
import json
import numpy as np
from prepare import here,work,store
from quarters import once

def coefficients(plan,real):
    if real:
        t=np.array(plan["roots"])
        M=np.array([np.ones(3),t,t*t]).T
    else:
        r=plan["tr"];c=complex(*plan["tc"])
        M=np.array([[1,r,r*r],[1,c.real,(c*c).real],[0,c.imag,(c*c).imag]])
        M[1:]*=np.sqrt(2)
    u,v=np.array([M@np.array([d["U"],d["V"]]).T for d in plan["pair"]]).transpose(2,0,1)
    dot=(u*v).sum(axis=1)
    return [dot/(u*u).sum(axis=1),dot/(v*v).sum(axis=1)]
for tag in ("billion","regular"):
    for real in (False,True):
        if real:
            plans=json.loads((here/("real-cubic-forms-"+tag+"-plans.json")).read_text())[:7]
            results=json.loads((here/("real-cubic-forms-"+tag+"-cases.json")).read_text())
            plan=min(plans,key=lambda q:sum(t["wrong"]for t in results if q["poly"]==t["poly"] and q["R"]==t["R"]))
            name=tag+"-real-forms-control-plain"
        else:
            filename="small-cubic-plans.json" if tag=="billion" else "small-cubic-998-plans.json"
            plan=json.loads((here/filename).read_text())[0]
            name=tag+"-cubic-split-control"
        base=(work/(name+".cpp")).read_text()
        for axis,bias in enumerate(coefficients(plan,real)):
            i=base.index("        auto coordinate=[&](double k)") if real else base.index("    auto r=[&](double k)",base.index("namespace cubic_fft {"))
            j=base.index("    };\n    for(size_t i=0",i) if real else base.index("    auto lane=",i)
            offset="        " if real else "    "
            body="""constexpr double bias[2]=BIAS;
const double ka=quotients[operand][AXIS],kb=quotients[operand][OTHER];
auto second=x*kb-round(x*(kb/double(p)))*p;
auto first=x*ka-round(x*(ka/double(p))+second*(bias[operand]/p))*p;
""".replace("AXIS",str(axis)).replace("OTHER",str(1-axis)).replace("BIAS","{"+",".join(float(v).hex()for v in bias)+"}")
            if real:body+="return std::array{"+("first,second" if axis==0 else "second,first")+"};"
            else:body+="auto a="+("first,b=second" if axis==0 else "second,b=first")+";"
            code=base[:i]+offset+body.replace("\n","\n"+offset)+"\n"+base[j:]
            store(name+"-basis"+str(axis),code)
