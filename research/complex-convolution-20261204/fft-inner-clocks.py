"""Separate both forwards, the fused leaf and the inverse in the three published solvers."""
from prepare import here, store
from quarters import once

clock = """
namespace inner_clock {
    long long ns[10][3]{};
    unsigned calls[10][3]{};
    long long now() {
        timespec t;
        clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);
        return t.tv_sec*1000000000LL+t.tv_nsec;
    }
    void add(unsigned phase,unsigned step,long long& start) {
        long long stop=now();
        ns[phase][step]+=stop-start;
        ++calls[phase][step];
        start=stop;
    }
    struct report {
        ~report() {
            for(unsigned p=0;p<10;++p) if(calls[p][0])
                std::fprintf(stderr,"%u %u %u %u %lld %lld %lld\\n",p,calls[p][0],calls[p][1],calls[p][2],
                             ns[p][0],ns[p][1],ns[p][2]);
        }
    };
}
"""
programs = {"billion":"billion-low-words","regular":"regular-bounded-packed","large":"large-unwrapped-release-input"}
for tag, name in programs.items():
    src = (here/(name+".cpp")).read_text()
    header = "#include <bits/stdc++.h>\n#include <immintrin.h>\n#pragma GCC optimize"
    src = once(src, header, header.replace("#pragma GCC optimize",clock+"\n#pragma GCC optimize"))
    src = once(src,"int main() {","int main() {\n    inner_clock::report accounting;")
    if tag == "large":
        i = src.index("        void cache_product(")
        j = src.index("        static constexpr size_t pre_evals", i)
        kernel = src[i:j]
        mark = "                transform<false, n, block, 0, true,4>(n, false, offset, block);"
        kernel = once(kernel,mark,"                auto timer=inner_clock::now();\n"+mark)
        mark = "                dot_fused16<n, Square>(b, offset, block);"
        kernel = once(kernel,mark,"                inner_clock::add(Neg,0,timer);\n"+mark+"\n                inner_clock::add(Neg,1,timer);")
        mark = "                transform<true, n, block, 0, true,4>(n, false, offset, block);"
        kernel = once(kernel,mark,mark+"\n                inner_clock::add(Neg,2,timer);")
    else:
        i = src.index("        void forward() {",src.index("template<int Phase> struct phasevector"))
        j = src.index("        // Radix-64",i)
        kernel = src[i:j]
        kernel = once(kernel,"if(!fused_leaves()) {return fft();}","if(!fused_leaves()) {return fft();}\n            auto timer=inner_clock::now();")
        kernel = once(kernel,'checkpoint("fft");','inner_clock::add(Phase,0,timer);checkpoint("fft");')
        kernel = once(kernel,"dot_fused16<0>(t, 0, n);","auto timer=inner_clock::now();\n            dot_fused16<0>(t, 0, n);\n            inner_clock::add(Phase,1,timer);")
        kernel = once(kernel,'checkpoint("ifft");','inner_clock::add(Phase,2,timer);checkpoint("ifft");')
    store(tag+"-inner-clocks",src[:i]+kernel+src[j:])
