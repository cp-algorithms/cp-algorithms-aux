"""Center the lifted coefficients by subtracting a kernel vector before dividing."""
from prepare import work,store
from quarters import once

for tag in ("billion","regular"):
    s=(work/(tag+"-word-plane-plain.cpp")).read_text()
    start=s.index("namespace cubic_fft {")
    head,s=s[:start],s[start:]
    mark="template<uint32_t P,int U0,int U1,int V0,int V1,int Q,int T,int Bits>"
    s=once(s,mark,"""struct word_bias {uint32_t digits;int l,h;};
template<int operand> word_bias input_bias(auto const& input) {
    constexpr size_t samples=256;
    uint64_t sum=0;
    for(size_t i=0;i<samples;++i)sum+=input[i*(input.size()/samples)];
    double mean=double(sum)/(double(samples)*p);
    int a=std::lround(quotients[operand][0]*mean),b=std::lround(quotients[operand][1]*mean);
    auto const& u=plane_kernel[operand];
    return {uint32_t(uint16_t(a))|(uint32_t(uint16_t(b))<<16),a*u[0]+b*u[2],a*u[1]+b*u[3]};
}
""" + mark)
    s=once(s,"inline auto word_plane(u32x8 x)","inline auto word_plane(u32x8 x,word_bias bias)")
    s=once(s,"    auto dot=[&]<int u,int v>() {","    digits=_mm256_sub_epi16(digits,_mm256_set1_epi32(bias.digits));\n    auto dot=[&]<int u,int v>() {")
    s=once(s,"auto l=lanes(x>>16)+((lanes(x&65535)-dot.template","auto l=lanes(x>>16)-(bias.l>>16)+((lanes(x&65535)-(bias.l&65535)-dot.template")
    s=once(s,"auto h=(-dot.template operator()<U1,V1>())>>16;","auto h=(-dot.template operator()<U1,V1>()-bias.h)>>16;")
    s=once(s,"word_digits(u32x8 x)","word_digits(u32x8 x,word_bias bias)")
    a=s.index("template<int operand> auto word_digits")
    b=s.index("template<size_t j> u32x8 project_three(",a)
    part=s[a:b];assert part.count(">(x);")==2
    s=s[:a]+part.replace(">(x);",">(x,bias);")+s[b:]
    mark="    auto real_fill=[&]<int operand>(auto const& input,auto& out) {"
    s=once(s,mark,mark+"\n        auto bias=input_bias<operand>(input);")
    s=once(s,"word_digits<operand>(load(input,j))","word_digits<operand>(load(input,j),bias)")
    name=tag+"-word-plane-centered"
    store(name,head+s)
    store(name+"-raw",head+once(s,"    if(!product_check::certified(a,b,answer)) return false;",""))
