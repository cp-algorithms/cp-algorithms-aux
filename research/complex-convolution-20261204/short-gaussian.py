"""Compare a single Gaussian block transform and overlap-add on the 701 ms Large source."""
from prepare import here, store
from quarters import once

source = (here / "gaussian-interval.cpp").read_text()
marker = "template<bool plain>\nvoid convolve("
source = once(source, marker, (here / "short-gaussian.hpp").read_text() + "\n" + marker)
source = once(source, "io::Writer& out, size_t n, size_t m) {",
              "io::Writer& out, size_t n, size_t m, bool short_product = false) {")
source = once(source, "        if (!constant_product(a,b))",
              "        if(short_product) short_gaussian_product<BLOCK_SIZE>(a,b);\n        else if (!constant_product(a,b))")
source = once(source, "    if (!overlap_add",
              "    if (overlap_add && small >= 64 && small <= 2048) convolve<true>(in,out,n,m,true);\n    else if (!overlap_add")
for length in (8192, 16384):
    store("large-short-gaussian-" + str(length), once(source, "BLOCK_SIZE", str(length)))
