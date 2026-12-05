"""Wrap the existing cubic folding loop around evaluation at one uniform cubic field element."""
from prepare import here, store, work
from quarters import once


def make(width):
    source = (work / "billion-block-certificate-64.cpp").read_text()
    start = source.index("using folded=std::array<field_value,check_block>;")
    stop = source.index("\n}\n\nnamespace centered {", start)
    source = source[:start] + (here / "companion-horner.hpp").read_text() + source[stop:]
    return once(source, "constexpr size_t check_block=64;", f"constexpr size_t check_block={width};")


if __name__ == "__main__":
    for width in (32,64,128,256):
        store(f"billion-companion-horner-{width}", make(width))
