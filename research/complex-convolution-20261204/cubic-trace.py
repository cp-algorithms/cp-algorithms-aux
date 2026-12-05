from prepare import work,store
from quarters import once
for label in ("cubic","parity"):
    path="billion-"+label+"-control"
    s=(work/(path+".cpp")).read_text()
    mark="    Words answer(2*n);\n    const vftype rs="
    s=once(s,mark,"    FILE* trace=std::fopen(std::getenv(\"CUBIC_TRACE\"),\"wb\"); if(!trace) std::abort();\n"+mark)
    mark="            auto c=x.at(k)*(cs*ic.at(k));"
    s=once(s,mark,mark+"""
            std::array<vftype,3> stages{r,real(c),imag(c)};
            if(std::fwrite(stages.data(),sizeof(vftype),3,trace)!=3)std::abort();""")
    mark="    answer.resize(2*n-1);\n    // Untimed-correctness"
    s=once(s,mark,"    std::fclose(trace);\n"+mark)
    store("billion-"+label+"-trace",s)
