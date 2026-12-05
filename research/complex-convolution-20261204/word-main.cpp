using base = cp_algo::math::modint<998244353>;
using gaussian_ring = cp_algo::math::fft::quadratic<base>;

void read_words(io::Reader& in, uint32_t* dst, size_t count) {
    // A failed fixed-width probe reads up to 82 bytes ahead. The final
    // two tokens plus the reader's 64 padding bytes cover the shortest input.
    size_t fixed = count > 2 ? count - 2 : 0;
    if (fixed) io::read_fixed(in, dst, fixed);
    if (fixed < count) io::read_bulk(in, dst + fixed, count - fixed);
}

template<bool plain>
void convolve(io::Reader& in, io::Writer& out, size_t n, size_t m) {
    using entry = std::conditional_t<plain, uint32_t, base>;
    std::vector<entry, raw_alloc<entry>> a, b;
    a.reserve(std::bit_ceil(n + m - 1));
    a.resize(n);
    b.resize(m);
    constexpr size_t block = fields10::kBlock;
    alignas(64) std::array<uint32_t, plain ? 1 : block> words;
    auto read = [&](auto& xs) {
        if constexpr (plain) {
            read_words(in, xs.data(), xs.size());
        } else {
            for (size_t i = 0; i < xs.size(); i += block) {
                size_t k = std::min(block, xs.size() - i);
                read_words(in, words.data(), k);
                for (size_t j = 0; j < k; ++j) xs[i+j].setr(words[j]);
            }
        }
    };
    read(a);
    read(b);
    if constexpr (plain) gaussian_ring::mul_branches(a,b,false);
    else cp_algo::math::fft::mul(a,b);
    alignas(64) std::array<char, fields10::kTextBytes> text;
    for (size_t i = 0; i < a.size(); i += block) {
        const size_t k = std::min(block, a.size() - i);
        const uint32_t* data;
        if constexpr (plain) data = a.data() + i;
        else {
            for (size_t j = 0; j < k; ++j) words[j] = a[i+j].getr();
            data = words.data();
        }
        fields10::write(out, data, k, text.data(), i + k == a.size());
    }
}

int main() {
    io::Reader in;
    io::Writer out;
    const size_t n = in.read<uint32_t>(), m = in.read<uint32_t>();
    if (!n || !m) {
        out.write('\n');
        return 0;
    }
    const auto [small, large] = std::minmax(n,m);
    bool overlap_add = small <= 4096 && large >= (1u << 20) && large / small >= 64;
    if (!overlap_add && gaussian_ring::usable(n,m)) convolve<true>(in,out,n,m);
    else convolve<false>(in,out,n,m);
}
