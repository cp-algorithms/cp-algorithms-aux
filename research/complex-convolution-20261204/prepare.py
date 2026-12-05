"""Compare the published arithmetic with one credited submission-only driver."""
from hashlib import sha256
import json
from pathlib import Path

here = Path(__file__).resolve().parent
repo = here.parents[1]
work = repo / ".verify-helper/cache/lc-fft-20261204"
report = json.loads((here / "opening.json").read_text())["problems"]


def published(problem, user):
    entry = report[problem][user]
    raw = (work / f"{entry['id']}.cpp").read_bytes()
    assert sha256(raw).hexdigest() == entry["sha256"]
    return raw.decode()


def store(name, data):
    dest = work / (name + ".cpp")
    if dest.exists():
        assert dest.read_text() == data, name
    else:
        with dest.open("x") as f:
            f.write(data)
    print(name, sha256(data.encode()).hexdigest())


def main():
    large = "convolution_mod_large"
    other = "convolution_mod_1000000007"
    reader_src = published(large, "Aiyiyi")
    reader = reader_src[reader_src.index("// lib/io/fixed32.hpp\n"):reader_src.index("// lib/ntt/product.hpp\n")]
    writer_src = published(other, "Aiyiyi")
    start = writer_src.index("// Fixed-width output of values < 10^9")
    writer = writer_src[start:writer_src.index("// lib/run/early.hpp\n", start)]
    last10 = writer.index("}  // namespace fields10\n") + len("}  // namespace fields10\n")
    template = (here / "matched-main.cpp.in").read_text()
    assert template.count("WRITE_BLOCK") == 1
    for tag, task in [("regular", "convolution_mod"), ("large", large), ("billion", other)]:
        original = published(task, "adamant")
        if tag == "large":
            end = original.index('#line 6 "', original.index("void mul(auto &a, auto const& b)"))
            allocator = original[original.index("// Grows without initializing"):original.rindex("int main()")]
        else:
            if tag == "billion":
                end = original.index("// lib/io/bulk32.hpp\n")
            else:
                end = original.index("#include <sys/mman.h>", original.index("void mul(auto &a, auto const& b)"))
            allocator = ""
        credit = "// Complex FFT with I/O from Aiyiyi (lc-opt), submissions 409657 and 409640.\n// Submission assembly and experiment assisted by Codex.\n"
        prefix = credit + original[:end] + "\n" + allocator
        write = "fields10::write(out, words.data(), k, text.data(), last);"
        if tag == "billion":
            write = ("bool wide = std::any_of(words.begin(), words.begin() + k, "
                     "[](uint32_t v) { return v >= 1000000000; });\n"
                     "        if (wide) fields11::write(out, words.data(), k, text.data(), last);\n"
                     "        else " + write)
        driver = (template.replace("PRIME", "1000000007" if tag == "billion" else "998244353")
                  .replace("POLYNOMIAL", "std::vector<base, raw_alloc<base>>" if allocator else "cp_algo::big_vector<base>")
                  .replace("TEXT_BYTES", ("fields11" if tag == "billion" else "fields10") + "::kTextBytes")
                  .replace("WRITE_BLOCK", write))
        code = prefix + reader + (writer if tag == "billion" else writer[:last10]) + "\n" + driver
        store(tag + "-matched", code)


if __name__ == "__main__":
    main()
