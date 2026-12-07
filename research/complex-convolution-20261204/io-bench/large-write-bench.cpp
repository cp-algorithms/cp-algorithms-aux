// Split of the Large output cost: format only, format+write, write only, by chunk size.
// Usage: bench MODE CHUNK_VALUES > target   (MODE: format | both | write)
#define main lc_main
#include "../../../.verify-helper/cache/lc-fft-20261204/large-park-right.cpp"
#undef main
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <sys/resource.h>
int main(int argc, char** argv) {
    const std::string mode = argv[1];
    const size_t chunk = std::strtoull(argv[2], nullptr, 10);  // values per write, multiple of 16
    const size_t N = (size_t(1) << 25) - 1;  // 2^24 + 2^24 - 1 outputs
    std::vector<uint32_t> v(N);
    std::mt19937 g(1);
    for (auto& x : v) x = g() % 998244353;
    std::vector<char, raw_alloc<char>> text(10 * chunk + 64);
    char* t = text.data();
    if (mode == "write") fields10::detail::format(t, v.data(), chunk, fields10::detail::kConstants);
    rusage r0, r1;
    getrusage(RUSAGE_SELF, &r0);
    auto w0 = std::chrono::steady_clock::now();
    unsigned sink = 0;
    for (size_t i = 0; i < N; i += chunk) {
        const size_t k = std::min(chunk, N - i);
        if (mode != "write") fields10::detail::format(t, v.data() + i, (k + 15) / 16 * 16, fields10::detail::kConstants);
        if (mode == "format") sink += t[10 * k - 2];
        else for (size_t o = 0, s = 10 * k; o < s;) { ssize_t p = ::write(1, t + o, s - o); if (p <= 0) std::abort(); o += p; }
    }
    auto w1 = std::chrono::steady_clock::now();
    getrusage(RUSAGE_SELF, &r1);
    auto ms = [](timeval a, timeval b) { return (b.tv_sec - a.tv_sec) * 1e3 + (b.tv_usec - a.tv_usec) / 1e3; };
    std::fprintf(stderr, "%s %zu wall %.1f user %.1f sys %.1f sink %u\n", mode.c_str(), chunk,
                 std::chrono::duration<double, std::milli>(w1 - w0).count(), ms(r0.ru_utime, r1.ru_utime), ms(r0.ru_stime, r1.ru_stime), sink);
}
