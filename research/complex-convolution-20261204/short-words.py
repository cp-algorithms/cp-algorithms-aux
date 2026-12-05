"""Test the same word-buffer I/O on the short Gaussian FFT and lc-opt NTT."""
from prepare import here, store, work
from quarters import once

alias = "using base=cp_algo::math::modint<998244353>;"
kernel = (here / "short-gaussian.hpp").read_text()
definitions = alias + "\nusing gaussian_ring=cp_algo::math::fft::quadratic<base>;\n" + kernel
signature = "bool dense_words(io::Reader& in, io::Writer& out, size_t n, size_t m) {"
eligibility = """    const size_t large=std::max(n,m),small=std::min(n,m);
    const bool short_product=small>=64 && small<=2048 && large>=(1u<<17) && large/small>=64;
"""
for profiling, name in [(False, "regular-short-words-8192"), (True, "profile-998-short-words")]:
    source = ((work / "profile-998-fft.cpp") if profiling else (here / "regular-bounded-packed.cpp")).read_text()
    source = once(source, alias, "")
    source = once(source, signature, definitions + "\n" + signature + "\n" + eligibility)
    dispatch = source.index("    if (length < (1u<<14)", source.index(signature))
    end = source.index(" return false;", dispatch)
    condition = source[dispatch:end]
    source = once(source, condition, condition.replace("if (","if (!short_product && (",1) + ")")
    source = once(source, "    if (!centered::multiply(a,b)) packed_fft::multiply<998244353>(a,b,length);",
                  "    if (short_product) short_gaussian_product<8192>(a,b);\n"
                  "    else if (!centered::multiply(a,b)) packed_fft::multiply<998244353>(a,b,length);")
    if profiling:
        ntt = (work / "profile-998-ntt.cpp").read_text()
        def common_driver(code):
            a = code.index("// lib/io/fixed32.hpp\n")
            w = code.index("// Fixed-width output", a)
            reader_end = code.rindex("}  // namespace io", a, w) + len("}  // namespace io")
            clock = code.index("namespace measured {", w)
            end = code.index("\n}\n}", clock) + len("\n}\n}")
            return code[a:reader_end], code[w:end]
        assert common_driver(source) == common_driver(ntt)
    store(name, source)
    if not profiling:
        # The trial with a shorter first input had to fill a fresh output
        # buffer. Give the long operand capacity for its overlap before reading.
        pos=source.index(signature)
        head,tail=source[:pos],source[pos:]
        tail=once(tail,"    a.reserve(length);","""    if(short_product && n<m)b.reserve(need);
    else a.reserve(length);""")
        tail=once(tail,"    if (short_product) short_gaussian_product<8192>(a,b);","""    if (short_product) {
        if(n<m)a.swap(b);
        short_gaussian_product<8192>(a,b);
    }""")
        store("regular-short-long-buffer",head+tail)
