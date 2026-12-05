// Each block product fits the FFT, so its single Gaussian remainder is already
// the ordinary product. Carry only its overlap into the next output block.
template<size_t length>
void short_gaussian_product(auto& a, auto const& b) {
    using namespace cp_algo::math::fft;
    gaussian_ring::init();
    const bool long_first = a.size() >= b.size();
    const size_t n = std::max(a.size(), b.size());
    auto short_input = long_first ? std::span<uint32_t const>(b) : std::span<uint32_t const>(a);
    const size_t overlap = short_input.size() - 1, step = length - overlap;
    assert(overlap < step && gaussian_ring::d == 1);
    cvector fixed(length), current(length);
    std::span<uint32_t const> empty;
    gaussian_ring::fill<false, true>(fixed, short_input, empty, length, false, gaussian_ring::seed());
    const gaussian_ring::lattice lattice;
    const auto scale = vz + double(flen) / double(length);
    a.resize(n + overlap);
    const uint32_t* input = long_first ? a.data() : b.data();
    std::vector<uint32_t> carry(overlap), block(length);
    for(size_t start = 0; start < n; start += step) {
        const size_t count = std::min(step, n - start);
        std::span chunk(input + start, count);
        gaussian_ring::fill<false, true>(current, chunk, empty, length, false, gaussian_ring::seed());
        current.multiply(fixed);
        for(size_t i = 0; i < count + overlap; i += flen) {
            auto words = gaussian_ring::project<true>(current.at(i) * scale, false, lattice);
            std::memcpy(block.data() + i, &words, sizeof(words));
        }
        for(size_t i = 0; i < overlap; ++i) {
            uint32_t sum = block[i] + carry[i];
            block[i] = std::min(sum, sum - uint32_t(base::mod()));
        }
        std::copy_n(block.begin(), count, a.begin() + start);
        std::copy_n(block.begin() + count, overlap, carry.begin());
    }
    std::copy(carry.begin(), carry.end(), a.begin() + n);
}
