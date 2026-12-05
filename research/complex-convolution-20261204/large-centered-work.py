"""Use a consumed FFT buffer to preserve the original left operand on rejection."""
from prepare import work, store
from quarters import once

s=(work/"large-checked-real.cpp").read_text()
a=s.index("bool certified(auto const& a,auto const& b,auto const& c)")
b=s.index("\n}\n}",a)+2
s=s[:a]+"""using points_type=std::array<uint32_t,4>;
std::optional<points_type> fresh_points() {
    std::array<uint64_t,4> words;
    if(::getentropy(words.data(),sizeof(words))!=0)return std::nullopt;
    points_type points;
    for(size_t i=0;i<4;++i)points[i]=1+words[i]%(prime-1);
    return points;
}"""+s[b:]
start=s.index("namespace centered {")
head,s=s[:start],s[start:]
s=once(s,"    Words answer(2*n);","    a.resize(2*n);")
s=once(s,"shallow::save(answer,n+i,prefix);","shallow::save(a,n+i,prefix);")
mark="    x.template cache_product<false>(y);"
s=once(s,mark,mark+"""
    auto points=product_check::fresh_points();
    if(!points) {a.resize(n);return false;}
    auto left=std::span<const uint32_t>(a.data(),n);
    auto ax=product_check::fold_four(left,*points),by=product_check::fold_four(b,*points);
    // The transform has consumed y. Its storage can preserve a for the fallback.
    static_assert(std::is_trivially_copyable_v<vpoint>);
    auto backup=std::as_writable_bytes(std::span(y.r)).first(n*sizeof(uint32_t));
    std::memcpy(backup.data(),a.data(),backup.size());""")
s=once(s,"auto prefix = shallow::load(answer,n+i);","auto prefix = shallow::load(a,n+i);")
s=once(s,"shallow::save(answer,i,arithmetic::add(lo,prefix));","shallow::save(a,i,arithmetic::add(lo,prefix));")
s=once(s,"shallow::save(answer,n+i,arithmetic::add(hi,arithmetic::sub(u32x8{}+total,prefix)));",
       "shallow::save(a,n+i,arithmetic::add(hi,arithmetic::sub(u32x8{}+total,prefix)));")
s=once(s,"""    answer.resize(2*n-1);
    if (!constant && !product_check::certified(a,b,answer)) return false;
    a.swap(answer);""","""    a.resize(2*n-1);
    auto cz=product_check::fold_four(a,*points);
    for(size_t j=0;j<points->size();++j) {
        if(!product_check::agrees(ax[j],by[j],cz[j],(*points)[j])) {
            std::memcpy(a.data(),backup.data(),backup.size());
            a.resize(n);
            return false;
        }
    }""")
store("large-checked-real-work",head+s)
