using four_words=std::array<u32x4,2>;
using coordinates=std::array<vftype,3>;

four_words ordinary_projection(coordinates const& z) {
    std::array<u32x8,3> digits;
    for(size_t j=0;j<3;++j) {
        auto v=centered::residue(z[j]);
        digits[j]=__builtin_shufflevector(v,v,0,1,2,3,0,1,2,3);
    }
    auto a=project_three<0>(digits),b=project_three<1>(digits);
    return {__builtin_shufflevector(a,a,0,1,2,3),__builtin_shufflevector(b,b,0,1,2,3)};
}
// Exact low word of the nearest integer for |x|<2^51, including ties to even.
u32x4 nearest_word(vftype x) {
    auto bits=std::bit_cast<u32x8>(__builtin_assoc_barrier(x+(vz+0x1.8p52)));
    return __builtin_shufflevector(bits,bits,0,2,4,6);
}
template<size_t j> constexpr int32_t coefficient(size_t k) {
    return int32_t(projection[j][k])-(projection[j][k]>p/2 ? int32_t(p) : 0);
}
template<size_t j> u32x4 direct_word(coordinates const& z,std::array<u32x4,3> const& low) {
    constexpr int32_t a=coefficient<j>(0),b=coefficient<j>(1),c=coefficient<j>(2);
    static_assert(int64_t(std::abs(a))+std::abs(b)+std::abs(c)<5ull*p/6);
    // Rounding each input can move the scaled sum by at most 5/12. The
    // coefficient rounding and three floating operations contribute <0.84
    // at |z|<2^51. Rounding q costs at most another half. Hence |S-pq|<2p.
    auto q=z[0]*(double(a)/p)+z[1]*(double(b)/p)+z[2]*(double(c)/p);
    auto r=uint32_t(a)*low[0]+uint32_t(b)*low[1]+uint32_t(c)*low[2]-p*nearest_word(q);
    r+=u32x4(i32x4(r)<0)&(2*p);
    return r-(u32x4(r>=p)&p);
}
four_words direct_projection(coordinates const& z) {
    auto magnitude=[](vftype x){return vftype(_mm256_andnot_pd(_mm256_set1_pd(-0.),__m256d(x)));};
    auto bound=_mm256_max_pd(__m256d(magnitude(z[0])),_mm256_max_pd(__m256d(magnitude(z[1])),__m256d(magnitude(z[2]))));
    if(_mm256_movemask_pd(_mm256_cmp_pd(bound,_mm256_set1_pd(0x1p51),_CMP_LT_OQ))!=15)
        return ordinary_projection(z);
    std::array<u32x4,3> low{nearest_word(z[0]),nearest_word(z[1]),nearest_word(z[2])};
    return {direct_word<0>(z,low),direct_word<1>(z,low)};
}
