from prepare import here,work,store
from quarters import once

for tag,name in [("billion","billion-bounded"),("regular","regular-bounded-packed")]:
    src=(work/(name+".cpp")).read_text()
    a=src.index("template<int Phase> struct phasevector {")
    cvec,rest=src[:a],src[a:]
    marker="        static constexpr size_t pre_evals = 1 << 14;"
    body=once(rest,marker,(here/"recursive-quarter.hpp").read_text()+marker)
    for leaf in [1024,4096,16384]:
        for joint in [True,False]:
            code=once(body,"    x.forward(); y.forward(); x.multiply(y);",
                      f"    x.template recursive_product<{leaf},{str(joint).lower()}>(y);")
            store(f"{tag}-tree-{leaf}"+("-shared" if joint else ""),cvec+code)
