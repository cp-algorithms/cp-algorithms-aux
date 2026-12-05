// Process the real root and the two square roots of the complex root in turn.
// Their inverse transforms must survive until interpolation; the right-hand
// spectrum can be reused immediately after each product.
template<int operand, int branch>
void fill_one(auto const& words, spectrum_vector& out, weights const& scale) {
    const size_t n=words.size(),h=n/2;
    const vpoint s{vz+sr,vz+si};
    for(size_t i=0;i<h;i+=flen) {
        u32x4 lo,hi;
        std::memcpy(&lo,words.data()+i,sizeof(lo));
        std::memcpy(&hi,words.data()+h+i,sizeof(hi));
        auto [rl,cl]=lift<operand>(lo);
        auto [rh,ch]=lift<operand>(hi);
        if constexpr(branch==2) out[i/flen]={rl*scale.at(i),rh*scale.at(h+i)};
        if constexpr(branch==8) out[i/flen]=(cl+ch*s)*scale.at(i);
        if constexpr(branch==9) out[i/flen]=(cl-ch*s)*scale.at(i);
    }
}
