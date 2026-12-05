"""Add local-only phase clocks to the accepted dense FFT or its direct-word experiment."""
from prepare import published, store
from quarters import once

source = published("convolution_mod_1000000007","adamant")
marker = "template<int phase>\nvoid multiply_quarter("
source = once(source,marker,"""inline void elapsed(char const* label, double& start) {
    double stop=now();
    std::fprintf(stderr,"%s %.9f\\n",label,(stop-start)*1000);
    start=now();
}
"""+marker)
source = once(source,"    x.forward(); y.forward(); x.multiply(y);",
              """    double t=now();
    x.forward(); elapsed("forward",t);
    y.forward(); elapsed("forward",t);
    x.multiply(y); elapsed("multiply-inverse",t);""")
a=source.index("void three_left_buffers(")
b=source.index("bool linear_product(",a)
dense = once(source[a:b],"    using Q=", "    double t=now();\n    using Q=")
dense = once(dense,"    poly alias_cache;",'    elapsed("left-lift",t);\n    poly alias_cache;')
for phase,label in [(0,"right-lift"),(4,"after-positive"),(2,"after-negative"),(6,"after-plus-i")]:
    needle = f"    multiply_quarter<{phase}>"
    dense = once(dense,needle,f'    elapsed("{label}",t);\n'+needle)
    end = dense.index(";",dense.index(needle))+1
    dense=dense[:end]+" t=now();"+dense[end:]
dense = once(dense, "    }\n}\n\ntemplate<W P>\n", '    }\n    elapsed("interpolate",t);\n}\n\ntemplate<W P>\n')
source=source[:a]+dense+source[b:]
source=once(source,"int main() {\n    io::Reader in;",
            "int main() {\n    double t=shallow::now();\n    io::Reader in;")
source=once(source,"    read(a);read(b);","    read(a);read(b); shallow::elapsed(\"read\",t);")
source=once(source,"else a.clear();\n    alignas(64)","else a.clear(); shallow::elapsed(\"arithmetic\",t);\n    alignas(64)")
source=once(source,"    if(a.empty())out.write('\\n');","    if(a.empty())out.write('\\n');\n    out.flush(); shallow::elapsed(\"write\",t);")
store("billion-profile",source)
