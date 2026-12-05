"""Find output congruences supplied by the input planes and use them to correct rounding locally."""
import itertools
import json
import math
import runpy
import numpy as np
from measure import here

lib=runpy.run_path(str(here/"small-cubic.py"))
def find(poly):
    plan,dirs=lib["candidates"](poly,True);a,b,c=poly
    tr=plan["tr"];tc=complex(*plan["tc"])
    def ev(x,t):return x[0]+t*(x[1]+t*x[2])
    small_primes=(2,3,5,7,11,13,17,19)
    def relations(d):
        return {(p,t) for p in small_primes for t in range(p) if (t**3+a*t*t+b*t+c)%p==0
                and ev(d["e"],t)%p==ev(d["f"],t)%p==0}
    checks=[relations(d) for d in dirs]
    shifts=np.array([v for v in itertools.product(range(-3,4),repeat=3) if any(v)],dtype=np.int64).T
    error={};best={}
    def amp(z):
        x=abs(z)
        return max(1.,1/x)*(x*x-1)/(2*math.log(x)) if abs(x-1)>1e-8 else 1.
    for i,j in itertools.combinations_with_replacement(range(len(dirs)),2):
        rules=tuple(sorted(checks[i]|checks[j]))
        if not rules:continue
        if rules not in error:
            valid=np.ones(shifts.shape[1],dtype=bool)
            for p,t in rules: valid &= ev(shifts,t)%p==0
            if valid.any(): error[rules]=(ev(shifts[:,valid],tr)**2,np.abs(ev(shifts[:,valid],tc))**2)
            else:error[rules]=None
        pair=[dirs[i],dirs[j]]
        (x,y),(v,w)=[d["rms"] for d in pair]
        for offset in [0,1,-1]:
            if tr+offset>=0:continue
            rs=x*v*amp(tr+offset);cs=y*w*amp(tc+offset)
            e=error[rules]
            score=float((e[0]/rs**2+2*e[1]/cs**2).min()) if e is not None else 16/max(rs,cs)**2
            key=(rules,offset)
            if key not in best or score>best[key][0]:
                best[key]=score,dict(**plan,shift=offset,pair=pair,rules=rules,score=score,noise=[rs,cs])
    return [x[1] for x in sorted(best.values(),key=lambda t:-t[0])[:4]]

def correct(plan,obs):
    rounded=np.rint(obs).astype(np.int64)
    def admits(z):
        valid=np.ones(z.shape[1],dtype=bool)
        for p,t in plan["rules"]:
            valid &= (z[0]%p+t*(z[1]%p)+(t*t%p)*(z[2]%p))%p==0
        return valid
    bad=np.flatnonzero(~admits(rounded))
    if not len(bad):return rounded,0
    choices=rounded[:,bad];rem=obs[:,bad]-choices
    optimal=np.full(len(bad),np.inf);best=np.zeros_like(choices)
    tr=plan["tr"];tc=complex(*plan["tc"]);rs,cs=plan["noise"]
    for dr in itertools.product((-1,0,1),repeat=3):
        off=np.array(dr)[:,None];nextz=choices+off
        good=admits(nextz)
        if not good.any():continue
        x=rem-off
        er=(x[0]+tr*(x[1]+tr*x[2]))/rs
        ec=(x[0]+tc*(x[1]+tc*x[2]))/cs
        cost=er*er+2*(ec.real**2+ec.imag**2)
        use=good&(cost<optimal)
        best[:,use]=off;optimal[use]=cost[use]
    rounded[:,bad]+=best
    return rounded,len(bad)

if __name__=="__main__":
    plans=[]
    for poly in ([1,0,1],[1,1,-1],[0,0,-2],[1,-1,1],[0,1,-1],[1,2,-1],[0,1,-3],[1,1,2]):
        plans.extend(find(poly))
    plans.sort(key=lambda q:-q["score"])
    with (here/"cubic-local-plans.json").open("x") as f:json.dump(plans,f,indent=2)
    rows=[]
    for case in ["max_random_00","max_random_01","max_ans_zero_00","fft_killer_00","fft_killer_01"]:
        a,b,ans=lib["inputs"](case)
        for plan in plans[:8]:
            A,B=[lib["encode"](x,d,plan["R"],plan["S"])for x,d in zip([a,b],plan["pair"])]
            raw=lib["embeddings"](plan,A,B)
            fixed,flagged=correct(plan,raw)
            def errors(x):
                a=lib["project"](plan,x)
                return int(np.count_nonzero(a[:-1]!=ans))+int(a[-1]!=0)
            row=dict(case=case,poly=plan["poly"],shift=plan["shift"],rules=plan["rules"],
                     raw_wrong=errors(np.rint(raw).astype(np.int64)),flagged=flagged,corrected_wrong=errors(fixed))
            rows.append(row);print(case,plan["poly"],plan["rules"],flagged,row["corrected_wrong"],flush=True)
    with (here/"cubic-local-cases.json").open("x") as f:json.dump(rows,f,indent=2)
