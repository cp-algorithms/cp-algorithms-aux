"""Three random binomial remainders with two scalar evaluations of each block error."""
from fractions import Fraction

from prepare import here, store, work

fold = (here / "four-remainders.hpp").read_text()
fold = fold.replace("all four remainders","all three remainders").replace("fold_four","fold_three")
fold = fold.replace("remainder,4", "remainder,3").replace("uint32_t,4> const& points","uint32_t,3> const& points")
fold = fold.replace("lo[4]", "lo[3]").replace("hi[4]", "hi[3]").replace("powers{1,1,1,1}", "powers{1,1,1}")
fold = fold.replace("uint32_t,4> powers","uint32_t,3> powers").replace("weights[group][4]","weights[group][3]")
fold = fold.replace("wide even[4]{},odd[4]{}", "wide even[3]{},odd[3]{}").replace("q<4", "q<3")
check = (here / "quotient-evaluation.hpp").read_text()
for base, prime in [("billion-packed-cubic",1000000007),("regular-cubic-plane-four-batched",998244353)]:
    source = (work / (base + ".cpp")).read_text()
    start = source.index("constexpr size_t block=64;",source.index("namespace product_check {"))
    end = source.index("\n}\n\nnamespace centered {",start)
    for size in (4096,8192):
        failure = (Fraction(1048574//size,prime)+Fraction(size-1,prime)**2)**3
        assert failure < Fraction(1,10**19)
        print(prime, size, "maximum false-accept bound",float(failure))
        new = f"constexpr size_t block={size};\nusing remainder=std::array<uint32_t,block>;\n" + fold + check
        store(base + "-quotient-" + str(size), source[:start]+new+source[end:])
