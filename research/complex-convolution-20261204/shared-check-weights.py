"""Share the four check-power tables and fold the output when each FFT tile is ready."""
from prepare import here,work,store
from quarters import once

def shared(source):
    a=source.index("// Read all four remainders")
    b=source.index("bool agrees(",a)
    original=source[a:b]
    core=original[original.index("    for(size_t i=0;"):original.index("    std::array<remainder,4> values;")]
    a0=core.index("        uint32_t weights[group][4];")
    b0=core.index("        for(size_t j=0;j<block;j+=8)",a0)
    core=core[:a0]+"        auto* weights=table+i/block;\n"+core[b0:]
    finish=original[original.index("    std::array<remainder,4> values;"):].strip()
    code="""using points_type=std::array<uint32_t,4>;
using row_table=std::vector<points_type>;
std::optional<points_type> draw() {
    std::array<uint64_t,4> random;
    if(::getentropy(random.data(),sizeof(random))!=0)return std::nullopt;
    points_type points;
    for(size_t i=0;i<4;++i)points[i]=1+random[i]%(prime-1);
    return points;
}
row_table powers(points_type const& points,size_t n) {
    row_table table((n+block-1)/block);
    points_type row{1,1,1,1};
    for(auto& weights:table) {
        weights=row;
        for(size_t j=0;j<4;++j)row[j]=uint64_t(row[j])*points[j]%prime;
    }
    return table;
}
struct accumulator {
    using wide=simd<uint64_t,4>;
    static constexpr size_t group=16;
    static_assert(uint64_t(prime-1)*(prime-1)<=UINT64_MAX/group);
    wide lo[4][2][block/8]{},hi[4][2][block/8]{};
    void append(auto const& input,points_type const* table) {
"""+core+"""    }
    std::array<remainder,4> finish() const {
    """+finish+"\n};\n\n"
    code+="""auto fold_with(auto const& input,row_table const& table) {
    accumulator folded;
    folded.append(input,table.data());
    return folded.finish();
}
"""
    source=source[:a]+code+source[b:]
    a=source.index("    std::array<uint64_t,4> words;",source.index("bool certified("))
    b=source.index("    return true;",a)
    return source[:a]+"""    auto points=draw();
    if(!points)return false;
    auto table=powers(*points,c.size());
    auto x=fold_with(a,table),y=fold_with(b,table),z=fold_with(c,table);
    for(size_t i=0;i<4;++i)if(!agrees(x[i],y[i],z[i],(*points)[i]))return false;
"""+source[b:]

def tiled(source):
    a=source.index("namespace cubic_fft {")
    head,body=source[:a],source[a:]
    start=body.index("    for(size_t i=0;i<h;i+=8) {",body.index("auto coordinates="))
    end=body.index("    answer.resize(2*n-1);",start)
    old=body[start:end]
    old=once(old,"    for(size_t i=0;i<h;i+=8) {","        for(size_t i=begin;i<end;i+=8) {")
    body=body[:start]+"""    auto challenge=product_check::draw();
    if(!challenge)return false;
    auto table=product_check::powers(*challenge,2*n-1);
    product_check::accumulator output;
    constexpr size_t tile=8192;
    for(size_t begin=0;begin<h;begin+=tile) {
        size_t end=std::min(begin+tile,h);
"""+old+"""        for(size_t band: {size_t(0),h,n,n+h}) {
            size_t count=end-begin-(band==n+h && end==h);
            output.append(std::span(answer).subspan(band+begin,count),table.data()+(band+begin)/product_check::block);
        }
    }
"""+body[end:]
    body=once(body,"    if(!product_check::certified(a,b,answer)) return false;",
              """    auto ax=product_check::fold_with(a,table),by=product_check::fold_with(b,table),cz=output.finish();
    for(size_t j=0;j<4;++j)if(!product_check::agrees(ax[j],by[j],cz[j],(*challenge)[j]))return false;""")
    return head+body

for name in ("billion-packed-cubic","billion-packed-one-pass"):
    s=shared((work/(name+".cpp")).read_text())
    store(name+"-shared-powers",s)
    store(name+"-tiled-check",tiled(s))
