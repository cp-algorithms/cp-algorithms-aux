"""Emit complete lower-half formatter blocks as soon as the final spectrum is recovered."""
from prepare import here, store
from quarters import once

base = (here / "gaussian-interval.cpp").read_text()
start = base.index("        static void mul_branches(auto& a,")
end = base.index("        static void mul_single(auto& a,", start)
method = base[start:end]
method = once(method, "bool square) {", """bool square,
                                 void (*emit)(void*,uint32_t const*,size_t)=nullptr,
                                 void* target=nullptr,size_t output_block=0) {""")
method = once(method, """                for(size_t block=0;block<n;block+=(1<<18)) {
                    size_t end=std::min(n,block+(1<<18));
                    auto const* values=A.r.data()+(n==(1<<24)?(block>>18)*cvector::cache_gap:0);
                for(size_t i = block; i < end; i += 8) {""", """                const bool write_lower=negative && emit;
                for(size_t start=0;start<n;) {
                    size_t count=write_lower ? std::min(output_block,n-start) : n-start;
                    // A partial final block stays adjacent to the upper half for its usual write.
                    uint32_t* lower=LOWER_OUTPUT;
                    size_t i=start;
                    while(i<start+count) {
                        size_t end=std::min(start+count,((i>>18)+1)<<18);
                        auto const* values=A.r.data()+(n==(1<<24)?(i>>18)*cvector::cache_gap:0);
                        for(;i<end;i+=8) {""")
method = once(method, "std::memcpy(out + i, &lo, sizeof(lo));",
              "std::memcpy(lower + (i-start), &lo, sizeof(lo));")
method = once(method, """                }
                }
                checkpoint("quadratic recover");""", """                        }
                    }
                    if(write_lower && count==output_block)emit(target,lower,count);
                    start+=count;
                }
                checkpoint("quadratic recover");""")
for label, lower in (("full", "out+start"), ("scratch", "write_lower && count==output_block ? out : out+start")):
    code = base[:start] + once(method, "LOWER_OUTPUT", lower) + base[end:]
    text = "    alignas(64) std::array<char, fields10::kTextBytes> text;"
    code = once(code, text, "")
    code = once(code, "    read(a);", text + "\n    size_t first_output=0;\n    read(a);")
    code = once(code, "        if (!constant_product(a,b)) gaussian_ring::mul_branches(a,b,false);", """        if (!constant_product(a,b)) {
            if(n==m && n>=block && std::has_single_bit(n) && gaussian_ring::length(n,m)==n) {
                struct target_type {io::Writer& writer;char* text;};
                target_type target{out,text.data()};
                auto emit=[](void* ptr,const uint32_t* data,size_t count) {
                    auto& destination=*static_cast<target_type*>(ptr);
                    fields10::write(destination.writer,data,count,destination.text,false);
                };
                gaussian_ring::mul_branches(a,b,false,emit,&target,block);
                first_output=n-n%block;
            } else gaussian_ring::mul_branches(a,b,false);
        }""")
    code = once(code, "for (size_t i = 0; i < a.size(); i += block)", "for (size_t i = first_output; i < a.size(); i += block)")
    store("large-output-" + label, code)
