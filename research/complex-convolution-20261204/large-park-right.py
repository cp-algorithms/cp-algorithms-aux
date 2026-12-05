"""Full-size Large: park the first branch in the consumed right operand, so the upper half of `a` is never touched."""
from prepare import here, store
from quarters import once


def park(source):
    s = once(source, "        static void mul_branches(auto& a, auto const& b, bool square) {",
             "        // Set by the caller that can print the upper half from the right operand's storage.\n"
             "        static inline bool park_in_right = false, parked = false;\n"
             "        static void mul_branches(auto& a, auto const& b, bool square) {")
    s = once(s, "            auto* out = reinterpret_cast<uint32_t*>(std::data(a));\n            for(bool negative: {false, true}) {",
             """            auto* out = reinterpret_cast<uint32_t*>(std::data(a));
            // With two full operands, b is dead once its second lift is done. Lifting it before
            // the first projection frees 64 MiB of resident words for the parked branch and then
            // for the upper half of the answer; the upper half of a stays untouched.
            parked = park_in_right && !square && !cvector::fuse_forward && n == (1 << 24) && as == n && bs == n;
            auto* upper = parked ? const_cast<uint32_t*>(reinterpret_cast<const uint32_t*>(std::data(b))) : out + n;
            for(bool negative: {false, true}) {""")
    s = once(s, """                            fill<true, true>(B, b_lower, b_upper, n, negative, seed_b);
                            if(negative) {A.template cache_product<true>(B);}
                            else {A.template cache_product<false>(B);}""",
             """                            if(!(parked && negative)) fill<true, true>(B, b_lower, b_upper, n, negative, seed_b);
                            if(negative) {A.template cache_product<true>(B);}
                            else {A.template cache_product<false>(B);}
                            if(parked && !negative) fill<true, true>(B, b_lower, b_upper, n, true, seed_b);""")
    s = once(s, "                        std::memcpy(&plus, out + n + i, sizeof(plus));", "                        std::memcpy(&plus, upper + i, sizeof(plus));")
    s = once(s, "                        std::memcpy(out + n + i, &hi, sizeof(hi));", "                        std::memcpy(upper + i, &hi, sizeof(hi));")
    s = once(s, "                        std::memcpy(out + n + i, &sum, sizeof(sum));", "                        std::memcpy(upper + i, &sum, sizeof(sum));")
    s = once(s, "            a.resize(need);\n            out = reinterpret_cast<uint32_t*>(std::data(a));\n            for(size_t i = 0; i < tail; i++) {",
             "            if(parked) {assert(tail == 0); a.resize(n); return;}\n"
             "            a.resize(need);\n            out = reinterpret_cast<uint32_t*>(std::data(a));\n            for(size_t i = 0; i < tail; i++) {")
    s = once(s, "        else if (!constant_product(a,b) && !centered::multiply(a,b)) gaussian_ring::mul_branches(a,b,false);",
             "        else if (!constant_product(a,b) && !centered::multiply(a,b)) {\n"
             "            gaussian_ring::park_in_right = true;\n            gaussian_ring::mul_branches(a,b,false);\n        }")
    s = once(s, """    alignas(64) std::array<char, fields10::kTextBytes> text;
    for (size_t i = 0; i < a.size(); i += block) {""", """    alignas(64) std::array<char, fields10::kTextBytes> text;
    if constexpr (plain) if (gaussian_ring::parked) {
        // Lower half in a, upper half (n-1 words) in b.
        auto emit = [&](const uint32_t* data, size_t count, bool final) {
            for (size_t i = 0; i < count; i += block) {
                const size_t k = std::min(block, count - i);
                fields10::write(out, data + i, k, text.data(), final && i + k == count);
            }
        };
        emit(a.data(), n, false);
        emit(b.data(), m - 1, true);
        return;
    }
    for (size_t i = 0; i < a.size(); i += block) {""")
    return s


def populate(source):
    return once(source, "PROT_READ, MAP_PRIVATE | MAP_FIXED, fd, 0)", "PROT_READ, MAP_PRIVATE | MAP_FIXED | MAP_POPULATE, fd, 0)")


if __name__ == "__main__":
    base = (here / "large-centered-short.cpp").read_text()
    store("large-park-right", park(base))
    store("large-park-right-populate", populate(park(base)))
    store("large-populate", populate(base))
