import runpy
from prepare import here,work,store
from quarters import once
release=runpy.run_path(str(here/"contest-build.py"))["release"]
for tag,p in [("billion",1000000007),("regular",998244353)]:
    if tag=="billion":
        base=release((work/"billion-oriented.cpp").read_text(),p)
        store("billion-bounded-oriented",base)
    else:base=(work/"regular-bounded-packed.cpp").read_text()
    marker="template<W P,bool scaled>\nauto linear_lift_eight("
    base=once(base,marker,"}\n"+(here/"word-lift.hpp").read_text()+"\nnamespace shallow {\n"+marker)
    for exact in [True,False]:
        mode="true" if exact else "false"
        s=base
        if tag=="billion":
            a=s.index("    using Q=quadratic<modint<P>>;",s.index(marker))
            b=s.index("\n}",a)
            s=s[:a]+f"""    auto z=word_lift::read<P,{mode}>(input,i,state);
    const auto scale=scaled ? basis.scale : 1.;
    return std::array{{vpoint{{word_lift::convert<0>(z.re),word_lift::convert<0>(z.im)*scale}},
                      vpoint{{word_lift::convert<1>(z.re),word_lift::convert<1>(z.im)*scale}}}};"""+s[b:]
        else:
            a=s.index("    auto z=linear_lift_eight<p,false>(src,i,state,basis);")
            b=s.index("\n}",a)
            s=s[:a]+f"    auto z=word_lift::read<p,{mode}>(src,i,state);\n    return {{z.re,z.im}};"+s[b:]
        store(tag+"-word-"+("exact" if exact else "float"),s)
