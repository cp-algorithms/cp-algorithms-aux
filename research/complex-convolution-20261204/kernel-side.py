"""Cut kernel work in the cubic path: keep the answer in the consumed spectrum and prefault the input."""
from prepare import store, work
from quarters import once


def reuse(source):
    start = source.index("namespace cubic_fft {")
    head, tail = source[:start], source[start:]
    tail = once(tail, "template<class Words> bool multiply(Words& a,Words const& b) {",
                "template<class Words> bool multiply(Words& a,Words const& b,spectrum_vector& kept,std::span<uint32_t>& result) {")
    # h/flen points of 16*flen bytes are exactly 2n output words; the block is already resident.
    tail = once(tail, "    spectrum_vector{}.swap(w.r);\n    Words answer(2*n);\n",
                "    static_assert(sizeof(vpoint)==16*flen);\n"
                "    std::span<uint32_t> answer(reinterpret_cast<uint32_t*>(w.r.data()),2*n);\n")
    tail = once(tail, "    answer.resize(2*n-1);\n", "    answer=answer.first(2*n-1);\n")
    tail = once(tail, "    a.swap(answer);return true;", "    kept.swap(w.r);result=answer;return true;")
    tail = once(tail, "    if (!centered::multiply(a,b) && !cubic_fft::multiply(a,b)) {",
                "    cp_algo::math::fft::spectrum_vector kept;\n    std::span<uint32_t> result;\n"
                "    if (!centered::multiply(a,b) && !cubic_fft::multiply(a,b,kept,result)) {")
    tail = once(tail, "    constexpr size_t block = fields10::kBlock;\n",
                "    const uint32_t* values = result.empty() ? a.data() : result.data();\n"
                "    constexpr size_t block = fields10::kBlock;\n")
    tail = once(tail, "largest = std::max(largest,a[i+j]);", "largest = std::max(largest,values[i+j]);")
    tail = once(tail, "fields11::write(out,a.data()+i,k,text.data(),i+k==need);",
                "fields11::write(out,values+i,k,text.data(),i+k==need);")
    tail = once(tail, "fields10::write(out,a.data()+i,k,text.data(),i+k==need);",
                "fields10::write(out,values+i,k,text.data(),i+k==need);")
    return head + tail


def populate(source):
    return once(source, "PROT_READ, MAP_PRIVATE | MAP_FIXED, fd, 0)",
                "PROT_READ, MAP_PRIVATE | MAP_FIXED | MAP_POPULATE, fd, 0)")


if __name__ == "__main__":
    stacked = (work / "billion-stacked-half-certificate.cpp").read_text()
    kept = reuse(stacked)
    store("billion-stacked-reuse", kept)
    store("billion-stacked-reuse-populate", populate(kept))
    store("billion-low-words-reuse", reuse((work / "billion-low-words.cpp").read_text()))
