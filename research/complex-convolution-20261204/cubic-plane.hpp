// The selected lift lives in the integer plane L*e+H*f. The columns U,V
// generate the kernel in those two coordinates and have determinant +/-p.
PLANE_CONSTANTS
struct plane_digits {i32x4 l,h;};
template<int operand> plane_digits plane_lift(u32x4 words) {
    auto x=__builtin_convertvector(i32x4(words),vftype);
    auto q=u32x4(_mm256_cvtpd_epi32(__m256d(x*(quotients[operand][0]/p))));
    auto t=u32x4(_mm256_cvtpd_epi32(__m256d(x*(quotients[operand][1]/p))));
    auto const& k=plane_kernel[operand];
    return {i32x4(words-q*uint32_t(k[0])-t*uint32_t(k[2])),
            i32x4(u32x4{}-q*uint32_t(k[1])-t*uint32_t(k[3]))};
}
u32x4 pack_plane(plane_digits z) {
    return (u32x4(z.l)&((1u<<plane_bits)-1))|(u32x4(z.h)<<plane_bits);
}
plane_digits unpack_plane(u32x4 w) {
    return {i32x4(w<<(32-plane_bits))>>(32-plane_bits),i32x4(w)>>plane_bits};
}
template<int operand> auto plane_values(plane_digits z) {
    auto l=__builtin_convertvector(z.l,vftype),h=__builtin_convertvector(z.h,vftype);
    auto value=[&](size_t j){return l*plane_basis[operand][0][j]+h*plane_basis[operand][1][j];};
    return std::pair{value(0),vpoint{value(1),value(2)}};
}
template<int operand> std::pair<vftype,vpoint> lift(u32x4 w) {
    return plane_values<operand>(plane_lift<operand>(w));
}
