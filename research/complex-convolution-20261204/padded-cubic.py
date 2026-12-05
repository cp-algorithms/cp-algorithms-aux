"""Zero-pad unequal operands of a 2^20-point product to 2^19 words so they take the cubic path."""
from prepare import store, work
from quarters import once

s = (work / "billion-stacked-reuse-release.cpp").read_text()
s = once(s, "    a.reserve(length);\n    a.resize(n);\n    b.resize(m);\n",
         "    a.reserve(length);\n    a.resize(n);\n    b.reserve(length == (1u<<20) ? half : m);\n    b.resize(m);\n")
s = once(s, "    if (!centered::multiply(a,b) && !cubic_fft::multiply(a,b,kept,result)) {",
         """    // Zero padding keeps the product; only the first `need` words are printed.
    auto cubic = [&] {
        const bool pad = length == (1u<<20) && (n != half || m != half);
        if (pad) {
            a.resize(half); b.resize(half);
            std::memset(a.data()+n,0,(half-n)*sizeof(uint32_t));
            std::memset(b.data()+m,0,(half-m)*sizeof(uint32_t));
        }
        if (cubic_fft::multiply(a,b,kept,result)) { result = result.first(need); return true; }
        if (pad) { a.resize(n); b.resize(m); }
        return false;
    };
    if (!centered::multiply(a,b) && !cubic()) {""")
store("billion-stacked-reuse-padded", s)
