"""Use the same word-based FFT with 998244353's single output width."""
from prepare import store, work
from quarters import once

source = (work/"billion-direct-fixed.cpp").read_text()
arithmetic, tail = source.split("// lib/io/fixed32.hpp\n")
arithmetic = arithmetic.replace("1000000007", "998244353")
arithmetic = once(arithmetic,"if(d == 1) {a2 = b; b2 = -a;}", """if(d == 1) {
                a2 = b; b2 = -a;
                if (int64_t(b) * b2 > 0) { a2 = -a2; b2 = -b2; }
            }""")
start = tail.index("// problems/convolution/convolution_mod_1000000007/fields11.hpp")
end = tail.index("// Grows without initializing", start)
tail = tail[:start] + tail[end:]
tail = tail.replace("1000000007","998244353").replace("fields11::kTextBytes","fields10::kTextBytes")
start = tail.index("        uint32_t largest = 0;")
end = tail.index("    }", start)
tail = tail[:start]+"        fields10::write(out,a.data()+i,k,text.data(),i+k==need);\n"+tail[end:]
start = tail.index("        bool wide=false;")
end = tail.index("    }",start)
tail = tail[:start]+"""        for (size_t j=0; j<k; ++j) values[j]=a[i+j].getr();
        fields10::write(out,values.data(),k,text.data(),i+k==a.size());
"""+tail[end:]
assert "fields11" not in tail
store("regular-direct", "// Fixed-width reader from Aiyiyi, Library Checker submission 409657.\n"+
      arithmetic + "// lib/io/fixed32.hpp\n" + tail)
