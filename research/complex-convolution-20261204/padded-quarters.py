"""Apply the Large source's inter-block padding to separate 2^18-point FFTs."""
from prepare import work,store
from quarters import once

def padded(source,block,gap):
    start=source.index("template<int Phase> struct phasevector {")
    end=source.index("namespace shallow {",start)
    v=source[start:end]
    v=once(v,"template<int Phase> struct phasevector {","""template<int Phase,size_t Gap=0> struct phasevector {
        static constexpr size_t interval=INTERVAL;
        static size_t physical(size_t i) {return i/flen+(i/interval)*Gap;}""".replace("INTERVAL",str(block)))
    v=v.replace("r[k / flen]","r[physical(k)]")
    v=once(v,"return flen * r.size();","return flen * (r.size()-Gap*(r.size()/(interval/flen+Gap)));")
    v=v.replace("r.data()+(pos+length)/flen","r.data()+physical(pos+length)")
    pat="auto butterfly = [&](size_t offset,size_t length,size_t begin,size_t end) __attribute__((always_inline)) {"
    v=once(v,pat,pat.replace("auto butterfly","auto uninterrupted"))
    for term in ["offset+begin-origin","offset+begin+step-origin","offset+begin+2*step-origin","offset+begin+3*step-origin"]:
        v=once(v,"r.data()+("+term+")/flen","r.data()+physical("+term+")")
    marker="            if(top_only){"
    v=once(v,marker,"""            auto butterfly=[&](size_t off,size_t len,size_t begin,size_t end) __attribute__((always_inline)) {
                if constexpr(Gap!=0) {
                    if(len/4>=interval) {
                        while(begin<end) {
                            size_t stop=std::min(end,begin+interval-(off+begin)%interval);
                            uninterrupted(off,len,begin,stop);begin=stop;
                        }
                        return;
                    }
                }
                uninterrupted(off,len,begin,end);
            };
"""+marker)
    s=source[:start]+v+source[end:]
    marker="template<W P>\nvoid three_left_buffers("
    insert=f"""struct quarter_storage {{
    static constexpr size_t interval={block},gap={gap};
    spectrum_vector data;
    explicit quarter_storage(size_t vectors):data(vectors+(vectors/(interval/flen))*gap) {{}}
    vpoint& operator[](size_t k) {{return data[k+(k/(interval/flen))*gap];}}
}};
template<int phase> void multiply_quarter(quarter_storage& left,quarter_storage& right) {{
    phasevector<phase,quarter_storage::gap> a(0),b(0);
    a.r.swap(left.data);b.r.swap(right.data);
    a.forward();b.forward();a.multiply(b);
    a.r.swap(left.data);b.r.swap(right.data);
}}
"""
    s=once(s,marker,insert+marker)
    s=once(s,"    spectrum_vector work(h/flen),lower(h/flen),upper(h/flen),rhs(h/flen);",
           "    quarter_storage work(h/flen),lower(h/flen),upper(h/flen),rhs(h/flen);")
    return s

if __name__=="__main__":
    base=(work/"billion-bounded.cpp").read_text()
    for bm,gap in [(14,0),(14,1),(14,17),(14,65),(16,1),(12,1)]:
        store(f"billion-layout-{bm}-{gap}",padded(base,1<<bm,gap))
