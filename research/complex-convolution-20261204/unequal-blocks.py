"""Time the existing overlap-add FFT on short-by-long products of regular contest size."""
from prepare import work,store
from quarters import once

base=(work/"billion-cubic-split-verified-batched.cpp").read_text()
entry="    if(small<64 || has_short_tail(a.size(),b.size())"
start=base.index("        void mul_unbalanced(auto &a")
end=base.index("\n    }\n    void mul(auto &a",start)
for length in (4096,8192,16384,32768):
    guard=f"    if(small>=64 && small<={min(4096,length//4)} && large>=(1u<<17) && large/small>=64){{impl::mul_unbalanced(a,b);return;}}\n"
    fn=once(base[start:end],"constexpr size_t length = 1 << 15;",f"constexpr size_t length = {length};")
    used=once(base[:start]+fn+base[end:],entry,guard+entry)
    store(f"billion-unequal-block-{length}",used)
    old="                for(size_t i = 0; i < need; i++) {result[start + i] += work[i];}"
    used=once(used,old,"""                const size_t overlap=start ? y.size()-1 : 0;
                for(size_t i=0;i<overlap;++i)result[start+i]+=work[i];
                std::copy_n(work.begin()+overlap,need-overlap,result.begin()+start+overlap);""")
    store(f"billion-unequal-copy-{length}",used)
