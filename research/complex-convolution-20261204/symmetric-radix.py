"""Use one digit radix for both operands and a rational imaginary scale."""
from prepare import here, published, store, work
from quarters import once

template=(here.parent/"complex-convolution-20261202/goal-22ms/decimal-radix/decimal.hpp").read_text()
start=template.index("constexpr uint32_t common=")
end=template.index("template<bool wide>",start)
part="""constexpr uint32_t radix=RADIX, divisor=DIVISOR, norm=NORM;
constexpr double unit=std::sqrt(double(norm)/divisor);
static_assert((uint64_t(radix)*radix*divisor+norm)%prime==0);

vpoint digits(i32x4 words) {
    i32x4 x=words-(i32x4(words>int32_t(prime/2))&int32_t(prime));
    // Bias into the nonnegative integers before dividing. The bias is a known
    // multiple of the radix, so this is nearest-quotient digit splitting.
    constexpr int32_t offset=((int32_t(prime/2)/int32_t(radix))+1)*int32_t(radix);
    auto h=i32x4(u32x4(x+offset+int32_t(radix/2))/radix)-offset/int32_t(radix);
    auto l=x-h*int32_t(radix);
    return {__builtin_convertvector(l,vftype), __builtin_convertvector(h,vftype)*unit};
}

void fill(auto& dest, polynomial const& input, size_t n) {
    dest.r.resize(n/flen);
    size_t i=0;
    for (; i<input.size(); i+=8) {
        auto x=shallow::load(input,i);
        dest.at(i)=digits(i32x4(__builtin_shufflevector(x,x,0,1,2,3)));
        dest.at(i+flen)=digits(i32x4(__builtin_shufflevector(x,x,4,5,6,7)));
    }
    std::fill(dest.r.begin()+i/flen,dest.r.end(),vpoint{});
}

"""
base=template[:start]+part+template[end:]
base=base.replace("template<bool noisy>\nu32x4 project","inline u32x4 project")
start=base.index("    // Re =");end=base.index("\n}",start)
base=base[:start]+"    PROJECT"+base[end:]
base=once(base,"template<int phase,bool noisy>","template<int phase>")
start=base.index("    using quadratic_ring=");end=base.index("    x.forward();",start)
base=base[:start]+"    fill(x,a,n); fill(y,b,n);\n"+base[end:]
base=base.replace("project<noisy>","project").replace("template<bool noisy,bool verify>\n","").replace("branch<0,noisy>","branch<0>").replace("branch<4,noisy>","branch<4>")
base=once(base,"if constexpr(verify) if(!product_check::certified","if(!product_check::certified")
billion="""// R = 2*LL - 35*HH, I = LH + HL. The field value is (R+100000*I)/2.
    auto r=real(z)*(scale*2), i=imag(z)*(scale/unit);
    auto q=r*(1.0/prime)+i*(100000.0/prime);
    auto rem=low_word<true>(r)+100000u*low_word<false>(i)-prime*low_word<false>(q);
    rem+=u32x4(i32x4(rem)<0)&prime;
    return (rem+(rem&1)*prime)>>1;"""
regular="""// R = 119*LL - 128*HH, I = LH + HL. Since 119*2^23 = p-1,
    // the field value is -2^23*R + 2^15*I. Reduce both before combining.
    auto reduce=[](vftype x) {
        auto q=round(x*(1.0/prime));
        return vftype(_mm256_fnmadd_pd(__m256d(q),_mm256_set1_pd(prime),__m256d(x)));
    };
    auto r=reduce(round(real(z)*(119*scale)));
    auto i=reduce(round(imag(z)*(scale/unit)));
    auto value=reduce(32768*i-8388608*r);
    value=value<0 ? value+prime : value;
    return u32x4(_mm256_cvttpd_epi32(__m256d(value)));"""
for tag,p,radix,divisor,norm,project in [
        ("regular",998244353,32768,119,128,regular),
        ("billion",1000000007,50000,2,35,billion)]:
    assert (radix**2*divisor+norm)%p==0
    core=base.replace("RADIX",str(radix)).replace("DIVISOR",str(divisor)).replace("NORM",str(norm)).replace("PROJECT",project)
    src=published("convolution_mod_1000000007","adamant") if tag=="billion" else (work/"regular-quarters.cpp").read_text()
    marker='#line 6 ".verify-helper/cache/fft-shallow-roots-20260922-nnenmcu8/fused/prefix-107.cpp"'
    src=once(src,marker,core+"\n"+marker)
    marker=f"    if (shallow::linear_product<{p}>(a,b)) return;"
    src=once(src,marker,"    if (decimal_fft::multiply(a,b)) return;\n"+marker)
    store(tag+"-symmetric",src)
