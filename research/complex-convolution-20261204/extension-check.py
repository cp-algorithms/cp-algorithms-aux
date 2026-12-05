"""Replace the four scalar challenges by one sample from the cubic extension field."""
from prepare import here, work, store

name = "billion-cubic-split-verified-batched"
source = (work / (name + ".cpp")).read_text()
start = source.index("constexpr size_t block=64;", source.index("namespace product_check {"))
end = source.index("\n}\n\nnamespace centered {", start)
for width in (64, 256, 512):
    kernel = (here / "extension-check.hpp").read_text().replace("EXTENSION_BLOCK", str(width))
    store("billion-extension-" + str(width), source[:start] + kernel + source[end:])
