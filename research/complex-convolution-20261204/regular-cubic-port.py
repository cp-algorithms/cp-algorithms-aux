"""998244353: the cubic path with the answer kept in the consumed spectrum and unequal operands zero-padded."""
from prepare import store, work
from quarters import once


def port(source, pad):
    start = source.index("namespace cubic_fft {")
    head, t = source[:start], source[start:]
    t = once(t, "template<class Words> bool multiply(Words& a,Words const& b) {",
             "template<class Words> bool multiply(Words& a,Words const& b,spectrum_vector& kept,std::span<uint32_t>& result) {")
    t = once(t, "    spectrum_vector{}.swap(w.r);\n    Words answer(2*n);\n",
             "    static_assert(sizeof(vpoint)==16*flen);\n"
             "    std::span<uint32_t> answer(reinterpret_cast<uint32_t*>(w.r.data()),2*n);\n")
    t = once(t, "    answer.resize(2*n-1);\n", "    answer=answer.first(2*n-1);\n")
    t = once(t, "    a.swap(answer);return true;", "    kept.swap(w.r);result=answer;return true;")
    t = once(t, "    a.reserve(length);\n    a.resize(n);\n    b.resize(m);\n",
             "    a.reserve(length);\n    a.resize(n);\n    b.reserve(length == (1u<<20) ? half : m);\n    b.resize(m);\n")
    t = once(t, "    if (!centered::multiply(a,b) && !cubic_fft::multiply(a,b)) packed_fft::multiply<998244353>(a,b,length);",
             """    cp_algo::math::fft::spectrum_vector kept;
    std::span<uint32_t> result;
    // Zero padding keeps the product; only the first `need` words are printed.
    auto cubic = [&] {
        const bool pad = PAD && length == (1u<<20) && (n != half || m != half);
        if (pad) {
            a.resize(half); b.resize(half);
            std::memset(a.data()+n,0,(half-n)*sizeof(uint32_t));
            std::memset(b.data()+m,0,(half-m)*sizeof(uint32_t));
        }
        if (cubic_fft::multiply(a,b,kept,result)) { result = result.first(need); return true; }
        if (pad) { a.resize(n); b.resize(m); }
        return false;
    };
    if (!centered::multiply(a,b) && !cubic()) packed_fft::multiply<998244353>(a,b,length);
    const uint32_t* values = result.empty() ? a.data() : result.data();""".replace("PAD", "true" if pad else "false"))
    t = once(t, "fields10::write(out,a.data()+i,k,text.data(),i+k==need);", "fields10::write(out,values+i,k,text.data(),i+k==need);")
    return head + t


if __name__ == "__main__":
    for kind in ("conditional", "plain"):
        base = (work / f"regular-wide-plane-{kind}.cpp").read_text()
        store(f"regular-cubic-{kind}-reuse", port(base, False))
        store(f"regular-cubic-{kind}-padded", port(base, True))
        raw = once(port(base, True), "    if(!product_check::certified(a,b,answer)) return false;", "")
        store(f"regular-cubic-{kind}-padded-raw", raw)
