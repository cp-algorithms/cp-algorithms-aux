"""Release the input mapping immediately after parsing both polynomials."""
from prepare import here, work, store
from quarters import once

for name, path in [("large-release-input", here/"large-centered-short.cpp"),
                   ("large-unwrapped-release-input", work/"large-unwrapped.cpp")]:
    source = path.read_text()
    pos = source.index("template<bool plain>\nvoid convolve(")
    prefix, driver = source[:pos], source[pos:]
    driver = once(driver, "void convolve(io::Reader& in,", "void convolve(std::optional<io::Reader>& in,")
    assert driver.count("read_words(in,") == 2
    driver = driver.replace("read_words(in,", "read_words(*in,")
    driver = once(driver, "    read(b);", "    read(b);\n    in.reset();")
    driver = once(driver, "    io::Reader in;", "    std::optional<io::Reader> in(std::in_place);")
    assert driver.count("in.read<uint32_t>()") == 2
    driver = driver.replace("in.read<uint32_t>()", "in->read<uint32_t>()")
    store(name, prefix + driver)
