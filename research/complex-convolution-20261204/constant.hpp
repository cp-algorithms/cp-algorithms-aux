// Multiplication by c*(1+x+...+x^(m-1)) takes one interval sum per output.
bool constant_product(auto& a, auto const& b) {
    auto constant = [](auto const& v) {
        return std::all_of(v.begin()+1, v.end(), [&](uint32_t x) { return x == v.front(); });
    };
    const bool use_a = constant(b);
    if (!use_a && !constant(a)) return false;
    const uint32_t c = use_a ? b.front() : a.front();
    const size_t n = use_a ? a.size() : b.size(), m = use_a ? b.size() : a.size();
    a.resize(n+m-1);
    const uint32_t* input = use_a ? a.data() : b.data();
    constexpr uint32_t p = base::mod();
    uint32_t sum = 0;
    for (size_t i = 0; i < n; ++i) {
        sum += input[i];
        if (sum >= p) sum -= p;
        a[i] = sum;
    }
    std::fill(a.begin()+n, a.end(), sum);
    // Descending differences preserve every prefix until its last use.
    for (size_t i = a.size(); i-- > 0;) {
        uint32_t value = a[i];
        if (i >= m) {
            value += p-a[i-m];
            if (value >= p) value -= p;
        }
        a[i] = uint64_t(c)*value % p;
    }
    return true;
}
