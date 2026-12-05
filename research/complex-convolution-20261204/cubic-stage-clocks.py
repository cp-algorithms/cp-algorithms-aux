"""Measure lift, transforms, interpolation, verification and fallback in the complete clients."""
from prepare import work,store
from quarters import once

clock=r"""
namespace stage_clock {
long long elapsed[6]{};
int accepted=-1;
long long now() {
    timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts);
    return 1000000000LL*ts.tv_sec+ts.tv_nsec;
}
void mark(size_t slot,long long& since) {
    long long end=now();elapsed[slot]+=end-since;since=end;
}
void report() {
    std::fprintf(stderr,"%d",accepted);
    for(auto v:elapsed)std::fprintf(stderr," %lld",v);
    std::fputc('\n',stderr);
}
}
"""
for name in ("billion-bounded","billion-cubic-split-verified-batched","billion-cubic-geometric-verified"):
    s=(work/(name+".cpp")).read_text()
    mark="template<int phase>\nvoid multiply_quarter("
    s=once(s,mark,clock+mark)
    s=once(s,"    x.forward(); y.forward(); x.multiply(y);\n    x.r.swap(left);",
           "    long long t=stage_clock::now();x.forward();y.forward();x.multiply(y);stage_clock::mark(4,t);\n    x.r.swap(left);")
    if name!="billion-bounded":
        start=s.index("void fill_split(")
        pre,tail=s[:start],s[start:]
        tail=once(tail,"    phasevector<2> l(0),m(0);","    long long t=stage_clock::now();\n    phasevector<2> l(0),m(0);")
        tail=once(tail,"    product(l,m);product(x,y);product(z,w);","    stage_clock::mark(0,t);product(l,m);product(x,y);product(z,w);stage_clock::mark(1,t);")
        tail=once(tail,"    if(!product_check::certified(a,b,answer)) return false;","""    stage_clock::mark(2,t);stage_clock::accepted=product_check::certified(a,b,answer);
    stage_clock::mark(3,t);if(!stage_clock::accepted)return false;""")
        s=pre+tail
    mark="    read(a);\n    read(b);"
    # dense_words is outside namespace shallow.
    s=once(s,mark,mark+" long long entered=shallow::stage_clock::now();")
    a=s.index("bool dense_words(");b=s.index("    constexpr size_t block",s.index(mark,a))
    s=s[:b]+"    shallow::stage_clock::mark(5,entered);shallow::stage_clock::report();\n"+s[b:]
    store(name+"-stage-cost",s)
