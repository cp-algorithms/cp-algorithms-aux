"""Compute both small constant multiples exactly using the upper half of 16-bit products."""
from prepare import here,work,store
from quarters import once
for name in ("billion-cubic-split-verified-batched","billion-cubic-split-verified-batched-center-weighted"):
    s=(work/(name+".cpp")).read_text()
    a=s.index("template<int operand>\nvoid fill_split(")
    s=s[:a]+(here/"cubic-small-words.hpp").read_text()+"\n"+s[a:]
    a=s.index("    for(size_t i=0;i<h;i+=flen) {",a)
    b=s.index("\n}",a)
    s=s[:a]+"""    for(size_t i=0;i<h;i+=8) {
        auto lo=word_digits<operand>(load(a,i)),hi=word_digits<operand>(load(a,h+i));
        auto put=[&]<int half>() {
            size_t k=i+half*flen;
            auto [u,z]=word_embeddings<operand,half>(lo);
            auto [v,w]=word_embeddings<operand,half>(hi);
            real_fft.at(k)={u*rw.at(k),v*rw.at(h+k)};
            auto scale=cw.at(k);w=w*s;
            plus.at(k)=(z+w)*scale;minus.at(k)=(z-w)*scale;
        };
        put.template operator()<0>();put.template operator()<1>();
    }"""+s[b:]
    store(name+"-small-words",s)
