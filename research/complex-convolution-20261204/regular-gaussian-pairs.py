"""Interpolate pairs of Gaussian FFTs before reducing modulo 998244353."""
from prepare import here, store
from quarters import once

baseline = (here / "regular-short-words-8192.cpp").read_text()
start = baseline.index("    multiply_quarter<0>(x,y);", baseline.index("namespace packed_fft {"))
end = baseline.index("    a.resize(need);", start)
paired = """    // Combine the two real roots, then the two imaginary roots in Z[i].
    // For the second pair division by i just exchanges the two coordinates.
    multiply_quarter<0>(x,y);
    spectrum_vector saved;
    saved.swap(x);
    x.resize(h/flen);
    for (size_t i=0;i<h;i+=8) next.template operator()<4>(i);
    multiply_quarter<4>(x,y);
    auto sum=[&](size_t j) {return (saved[j]+x[j])*half_scale;};
    auto difference=[&](size_t j) {return (saved[j]-x[j])*half_scale;};
    for (size_t i=0;i<h;i+=8) {
        save(a,2*h+i,project(sum,i/flen));
        save(a,3*h+i,project(difference,i/flen));
        next.template operator()<2>(i);
    }
    multiply_quarter<2>(x,y);
    x.swap(saved);
    for (size_t i=0;i<h;i+=8) next.template operator()<6>(i);
    multiply_quarter<6>(x,y);
    for (size_t i=0;i<h;i+=8) {
        auto e=load(a,2*h+i),o=load(a,3*h+i);
        auto s=project(sum,i/flen);
        auto t=project([&](size_t j) {return -vi(difference(j));},i/flen);
        auto c0=A::half(A::add(e,s)),c1=A::half(A::add(o,t));
        save(a,i,c0); save(a,h+i,c1); save(a,2*h+i,A::sub(e,c0)); save(a,3*h+i,A::sub(o,c1));
    }
"""
paired_source = baseline[:start] + paired + baseline[end:]
store("regular-gaussian-pairs", once(paired_source, "    auto plain=[&](size_t k){return x[k]*scale;};\n", ""))

# Compare with the non-pruned, single ordinary product using the existing routine.
start = baseline.index("        static void mul_single(")
end = baseline.index("        // Both routines", start)
single = baseline[start:end]
single = once(single, "size_t n = length(as, bs), tail", "size_t n = fixed_d == 1 ? std::bit_ceil(need) : length(as,bs), tail")
single = once(single, "assert(available && d > 1);", "assert(available && (d > 1 || need <= n));")
single = single.replace("fill<false, false>", "fill<false, fixed_d == 1>").replace("project<false>", "project<fixed_d == 1>")
linear = baseline[:start] + single + baseline[end:]
linear = once(linear, "else if (!centered::multiply(a,b)) packed_fft::multiply<998244353>(a,b,length);",
              "else if (!centered::multiply(a,b)) {gaussian_ring::init(); gaussian_ring::mul_single(a,b,false);}")
store("regular-gaussian-linear", linear)
