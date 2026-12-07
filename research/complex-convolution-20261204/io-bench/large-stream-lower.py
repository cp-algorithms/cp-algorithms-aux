"""large-park-right-w1m-stream: in the parked full-size case, the second branch hands the
lower half of the answer to the formatter in 2^16-word chunks instead of storing it in a."""
from pathlib import Path
work = Path(__file__).resolve().parents[3] / ".verify-helper/cache/lc-fft-20261204"
s = (work / "large-park-right-w1m.cpp").read_text()
def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)
sub("        static inline bool park_in_right = false, parked = false;\n",
    "        static inline bool park_in_right = false, parked = false;\n"
    "        // Parked case: the lower half goes to lower_sink(context, words, count) in chunks of 2^16.\n"
    "        static inline void (*lower_sink)(void*, const uint32_t*, size_t) = nullptr;\n"
    "        static inline void* lower_context = nullptr;\n")
sub("""                auto scale = vz + double(flen) / double(n);
                for(size_t block=0;block<n;block+=(1<<18)) {""",
"""                auto scale = vz + double(flen) / double(n);
                const bool sink = parked && negative && lower_sink;
                alignas(64) static uint32_t chunk[1 << 16];
                for(size_t block=0;block<n;block+=(1<<18)) {""")
sub("""                        std::memcpy(out + i, &lo, sizeof(lo));
                        std::memcpy(upper + i, &hi, sizeof(hi));""",
"""                        std::memcpy(sink ? chunk + i % (1 << 16) : out + i, &lo, sizeof(lo));
                        std::memcpy(upper + i, &hi, sizeof(hi));
                        if(sink && (i + 8) % (1 << 16) == 0) lower_sink(lower_context, chunk, 1 << 16);""")
sub("""            gaussian_ring::park_in_right = true;
""", """            gaussian_ring::park_in_right = true;
            gaussian_ring::lower_context = &out;
            gaussian_ring::lower_sink = [](void* ctx, const uint32_t* words, size_t count) {
                alignas(64) static std::array<char, fields10::kTextBytes> text;
                fields10::write(*static_cast<io::Writer*>(ctx), words, count, text.data(), false);
            };
""")
sub("""        emit(a.data(), n, false);
        emit(b.data(), m - 1, true);""", """        if (!gaussian_ring::lower_sink) emit(a.data(), n, false);
        emit(b.data(), m - 1, true);""")
(work / "large-park-right-w1m-stream.cpp").write_text(s)
