"""Try the other two cubic fields whose NumPy FFTs passed all five broad 998244353 products."""
from fractions import Fraction
from itertools import combinations
import json
import mpmath as mp
import re

from prepare import here, store, work
from quarters import once

mp.mp.dps = 75
p = 998244353
plans = json.loads((here / "small-cubic-998-plans.json").read_bytes())
baseline = (work / "regular-cubic-plane-four-batched.cpp").read_text()

def cpp(x):
    if isinstance(x, list):
        return "{" + ",".join(map(cpp, x)) + "}"
    return str(x) if isinstance(x, int) else float(x).hex()

def update(code, spec, value):
    old, = [s for s in code.splitlines() if s.startswith(spec + "=")]
    return once(code, old, spec + "=" + value + ";")

def field(poly):
    plan = next(q for q in plans if q["poly"] == poly)
    roots = mp.polyroots([1, *poly])
    r = next(t for t in roots if not mp.im(t))
    c = next(t for t in roots if mp.im(t) > 0)
    offset = plan["shift"]
    sign = -1 if r + offset > 0 else 1
    real_wrap, complex_wrap = sign * (r + offset), sign * (c + offset)
    R, S = plan["R"], plan["S"]
    def mul(a,b):
        z = a[1]*b[1] % p
        return [(a[0]*b[0]-S*z)%p, (a[0]*b[1]+a[1]*b[0]-R*z)%p]
    a,b = plan["pair"]
    d = mul(a["s"],b["s"])
    conj = [(d[0]-R*d[1])%p, -d[1]%p]
    norm, zero = mul(d,conj)
    assert not zero
    divisor = [v*pow(norm,-1,p)%p for v in conj]
    cols = [mul(z,divisor) for z in [[1,0],[0,1],[-S%p,-R%p]]]
    outputs = [[(u-offset*v)%p for u,v in cols], [sign*v%p for u,v in cols]]
    # Solve the same kernel on integer coordinates of each plane.
    kernels, bases, lows, highs = [], [], [], []
    for d in [a,b]:
        e,f = d["e"],d["f"]
        i,j = next((i,j) for i,j in combinations(range(3),2) if e[i]*f[j] != f[i]*e[j])
        det = e[i]*f[j] - e[j]*f[i]
        uv = []
        for z in [d["U"], d["V"]]:
            u = Fraction(z[i]*f[j]-z[j]*f[i],det)
            v = Fraction(e[i]*z[j]-e[j]*z[i],det)
            assert u.denominator == v.denominator == 1
            assert all(u*s + v*t == w for s,t,w in zip(e,f,z))
            uv += [int(u),int(v)]
        k,t = d["k"]
        assert k*uv[0]+t*uv[2] == p and k*uv[1]+t*uv[3] == 0
        kernels.append(uv)
        lows.append(abs(uv[0])+abs(uv[2]))
        highs.append(abs(uv[1])+abs(uv[3]))
        def evaluate(x,t):
            return x[0]+t*(x[1]+t*x[2])
        bases.append([[evaluate(x,r),mp.re(evaluate(x,c)),mp.im(evaluate(x,c))] for x in [e,f]])
    bits = max(lows).bit_length()
    assert max(highs) < 1 << (32-bits)
    inverse = mp.matrix([[1,r,r*r],[1,c.real,(c*c).real],[0,c.imag,(c*c).imag]])**-1
    s = baseline
    for spec,value in [
        ("constexpr double quotients[2][2]",cpp([a["k"],b["k"]])),
        ("constexpr double interp[3][3]",cpp([[inverse[i,j] for j in range(3)] for i in range(3)])),
        ("constexpr uint32_t projection[2][3]",cpp(outputs)),
        ("constexpr int plane_bits",str(bits)),
        ("constexpr int plane_kernel[2][4]",cpp(kernels)),
        ("constexpr double plane_basis[2][2][3]",cpp(bases)),
        ("constexpr double log_real",cpp(mp.log(abs(real_wrap)))+",log_complex="+cpp(mp.log(abs(complex_wrap)))),
    ]:
        s = update(s,spec,value)
    root = mp.sqrt(complex_wrap)
    s = update(s,"constexpr double sr",",".join([cpp(root.real),"si="+cpp(root.imag),
                                                "isr="+cpp((1/root).real),"isi="+cpp((1/root).imag)]))
    angle = mp.arg(complex_wrap)
    pattern = r"Phase==8 \? [^ ]+ : Phase==9 \? [^ ]+ : \(Phase==7 \? [^ ]+ : "
    match, = re.findall(pattern,s)
    s = once(s,match,f"Phase==8 ? {cpp(angle)} : Phase==9 ? {cpp(angle-2*mp.pi)} : (Phase==7 ? {cpp(2*angle)} : ")
    return s

assert field([1,0,1]) == baseline
for poly, name in [([1,1,-1],"positive"),([1,-1,1],"negative")]:
    s = field(poly)
    store("regular-field-" + name, s)
    start = s.index("namespace cubic_fft {")
    store("regular-field-" + name + "-raw", s[:start] + once(s[start:],
        "    if(!product_check::certified(a,b,answer)) return false;", ""))
