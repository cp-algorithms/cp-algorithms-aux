// Each digit is stored in the basis 1,s,s² for s=y^B. Convert the short
// remainder to the original basis and evaluate it at the same y.
field_value finish(auto const& digits, field_value y, field_value s, field_value square) {
    field_value value{};
    for (size_t j = digits.size(); j-- > 0;) {
        value = times(value, y);
        auto [a,b,c] = digits[j];
        for (size_t k = 0; k < 3; ++k)
            value[k] = (value[k] + (k == 0 ? a : 0) + uint64_t(b)*s[k] + uint64_t(c)*square[k]) % prime;
    }
    return value;
}

// A nonzero error of degree D has at most D roots in F_(p³). Draw y after
// producing the proposed answer. If its block step has no cubic basis, bail out.
bool certified(auto const& a, auto const& b, auto const& c) {
    if(a.empty() || b.empty() || c.size()!=a.size()+b.size()-1) return false;
    std::array<uint64_t,3> words;
    if(::getentropy(words.data(), sizeof(words)) != 0) return false;
    field_value y;
    constexpr uint64_t limit = UINT64_MAX - UINT64_MAX % prime;
    for(size_t i = 0; i < 3; ++i) {
        if(words[i] >= limit) return false;
        y[i] = words[i] % prime;
    }
    auto s = y;
    static_assert(std::has_single_bit(check_block));
    for(size_t i = 1; i < check_block; i *= 2) s = times(s,s);
    if(s[1] == 0 && s[2] == 0) return false;
    companion ring(s);
    std::vector<field_value> weights((c.size()+check_block-1)/check_block);
    weights[0] = {1,0,0};
    for(size_t j = 1; j < weights.size(); ++j) weights[j] = ring.next(weights[j-1]);
    auto square = times(s,s);
    auto at_y = [&](auto const& input) {return finish(fold_blocks(input,weights), y, s, square);};
    return times(at_y(a),at_y(b)) == at_y(c);
}
