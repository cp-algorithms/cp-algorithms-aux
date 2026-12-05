"""Measure the shorter reader lifetime separately on the two regular FFTs."""
from prepare import here, work, store
from quarters import once

variants = [("billion",here/"billion-low-words.cpp"),("regular",here/"regular-short-words-8192.cpp"),
            ("billion-half-embedding",work/"billion-half-embedding-inverse.cpp")]
for tag, previous in variants:
    base = previous.read_text()
    start = base.index("bool dense_words(io::Reader& in,")
    driver = base[start:]
    driver = once(driver, "bool dense_words(io::Reader& in,", "bool dense_words(std::optional<io::Reader>& in,")
    driver = once(driver, "io::read_fixed(in,xs.data(),fixed);", "io::read_fixed(*in,xs.data(),fixed);")
    driver = once(driver, "io::read_bulk(in,xs.data()+fixed,2);", "io::read_bulk(*in,xs.data()+fixed,2);")
    driver = once(driver, "    read(b);\n", "    read(b);\n    in.reset();\n")
    driver = once(driver, "    io::Reader in;", "    std::optional<io::Reader> in(std::in_place);")
    driver = once(driver, "n=in.read<uint32_t>(),m=in.read<uint32_t>()", "n=in->read<uint32_t>(),m=in->read<uint32_t>()")
    driver = once(driver, "io::read_bulk(in,values.data(),k);", "io::read_bulk(*in,values.data(),k);")
    driver = once(driver, "    read(a);read(b);", "    read(a);read(b);\n    in.reset();")
    store(tag+"-release-reader", base[:start]+driver)
