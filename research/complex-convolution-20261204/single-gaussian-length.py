"""Try one tiled Gaussian product when the ordinary product fits 2^24 points."""
from prepare import here, store
from quarters import once

source = (here / "large-centered-short.cpp").read_text()
start = source.index("        static void mul_single(")
end = source.index("        // Both routines", start)
single = source[start:end]
single = once(single, "size_t n = length(as, bs), tail", "size_t n = fixed_d == 1 ? (1u << 24) : length(as, bs), tail")
single = once(single, "assert(available && d > 1);", "assert(available && (d > 1 || (d == 1 && need <= n)));")
single = single.replace("fill<true, false>", "fill<true, fixed_d == 1>")
single = single.replace("project<false>", "project<fixed_d == 1>")
source = source[:start] + single + source[end:]
source = once(source, "else if (!constant_product(a,b) && !centered::multiply(a,b)) gaussian_ring::mul_branches(a,b,false);",
              """else if (!constant_product(a,b) && !centered::multiply(a,b)) {
            // Below this transform length the ordinary product has no wrapped terms.
            if (std::bit_ceil(n + m - 1) == (1u << 24)) gaussian_ring::mul_single(a,b,false);
            else gaussian_ring::mul_branches(a,b,false);
        }""")
store("large-single-gaussian-length", source)

# Reuse the same single-product routine at all lengths and recover only the
# required output. The calling policy selects the tiled length.
source = once(source, "fixed_d == 1 ? (1u << 24) : length(as, bs)",
              "fixed_d == 1 ? std::bit_ceil(need) : length(as, bs)")
source = once(source, """        // a <- a * b for d > 1, or a <- a * a with square set: i is not in the ring, so two
        // branches could only be recombined as complex numbers, which is slower and less exact
        // than one full transform.""",
              """        // One full product modulo X^n-i. The Gaussian case takes n >= need,
        // so projecting its coefficients already gives the ordinary product.""")
start = source.index("        static void mul_single(")
end = source.index("        // Both routines", start)
single = source[start:end]
single = once(single, "            a.resize(n);", """            const size_t count = std::min(n, (need + flen - 1) / flen * flen);
            a.resize(count);""")
single = once(single, "block<n;block+=", "block<count;block+=")
single = once(single, "end=std::min(n,block+", "end=std::min(count,block+")
single = single.replace("fill<false, false>", "fill<false, fixed_d == 1>")
source = source[:start] + single + source[end:]
source = once(source, "// Below this transform length the ordinary product has no wrapped terms.",
              "// One tiled transform fits the whole product at this length.")
store("large-linear-gaussian", source)
source = once(source, "if (std::bit_ceil(n + m - 1) == (1u << 24))",
              "if (n + m - 1 <= (1u << 24) && gaussian_ring::length(n,m) == (1u << 23))")
store("large-unwrapped", source)
