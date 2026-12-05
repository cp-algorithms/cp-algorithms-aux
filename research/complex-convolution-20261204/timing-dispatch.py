"""Identify the actual fallback selected by the public cubic client on the two slow case shapes."""
from prepare import work,store
from quarters import once
s=(work/"billion-cubic-split-verified-batched.cpp").read_text()
mark="    if (!centered::multiply(a,b) && !cubic_fft::multiply(a,b)) {"
s=once(s,mark,"""    const bool narrow=centered::multiply(a,b);
    const bool cubic=!narrow && cubic_fft::multiply(a,b);
    std::fputs(narrow?"centered real\\n":cubic?"cubic\\n":"quadratic\\n",stderr);
    if (!narrow && !cubic) {""")
mark="    if (shallow::uneven_product<1000000007>(a,b)) return;"
s=once(s,mark,"""    if (shallow::uneven_product<1000000007>(a,b)) {
        std::fputs("short wrapped FFT\\n",stderr);return;
    }""")
store("billion-421644-dispatch",s)
