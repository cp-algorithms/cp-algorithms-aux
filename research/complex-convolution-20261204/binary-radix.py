"""Use the factorization 998244353 - 1 = (17*2048)*(14*2048)."""
from quarters import once
from prepare import here, store, work

old = here.parent / "complex-convolution-20261202/goal-22ms/decimal-radix/decimal.hpp"
kernel = old.read_text()
kernel = once(kernel, "common=10000, left=2*common, right=5*common",
              "common=2048, left=17*common, right=14*common")
kernel = once(kernel, "uint64_t(left)*right+7==prime", "uint64_t(left)*right+1==prime")
kernel = once(kernel, "std::sqrt(7.0/10)", "std::sqrt(1.0/238)")
start = kernel.index("template<uint32_t radix,bool noisy>")
end = kernel.index("template<bool wide>", start)
kernel = kernel[:start] + """template<uint32_t radix>
vpoint digits(i32x4 words) {
    const auto raw = __builtin_convertvector(words,vftype);
    const auto x = raw > prime/2 ? raw-prime : raw;
    const auto h = round(x*(1.0/radix));
    return {x-radix*h, h*((radix/common)*unit)};
}

template<uint32_t radix>
void fill(auto& dest, polynomial const& input, size_t n) {
    dest.r.resize(n/flen);
    size_t i=0;
    for (; i<input.size(); i+=8) {
        auto x=shallow::load(input,i);
        dest.at(i)=digits<radix>(i32x4(__builtin_shufflevector(x,x,0,1,2,3)));
        dest.at(i+flen)=digits<radix>(i32x4(__builtin_shufflevector(x,x,4,5,6,7)));
    }
    std::fill(dest.r.begin()+i/flen,dest.r.end(),vpoint{});
}

""" + kernel[end:]
kernel = once(kernel, "template<bool noisy>\nu32x4 project", "inline u32x4 project")
kernel = once(kernel, "// Re = LL - 7 HH and Im/unit = 2 HL + 5 LH.\n    // The field result is Re + 10000*(Im/unit).",
              "// Re = LL - HH and Im/unit = 17 HL + 14 LH. Both are integer coordinates.\n"
              "    // With at most 2^19 terms, |Re| < 2^48 and |Im/unit| < 2^52.")
kernel = once(kernel, "low_word<noisy>(r)+common*low_word<noisy>(i)", "low_word<false>(r)+common*low_word<true>(i)")
kernel = once(kernel, "template<int phase,bool noisy>", "template<int phase>")
start = kernel.index("    using quadratic_ring=")
end = kernel.index("    x.forward();", start)
kernel = kernel[:start] + "    fill<left>(x,a,n);\n    fill<right>(y,b,n);\n" + kernel[end:]
kernel = kernel.replace("project<noisy>", "project").replace("template<bool noisy,bool verify>\n", "").replace("branch<0,noisy>", "branch<0>").replace("branch<4,noisy>", "branch<4>")
kernel = once(kernel, "if constexpr(verify) if(!product_check::certified", "if(!product_check::certified")
source = (work / "regular-quarters.cpp").read_text()
marker = '#line 6 ".verify-helper/cache/fft-shallow-roots-20260922-nnenmcu8/fused/prefix-107.cpp"'
source = once(source, marker, kernel + "\n" + marker)
marker = "    if (shallow::linear_product<998244353>(a,b)) return;"
source = once(source, marker, "    if (decimal_fft::multiply(a,b)) return;\n" + marker)
store("regular-binary-radix", source)
