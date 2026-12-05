"""Pass the phase table with the spectrum, sharing the existing butterfly code."""
from prepare import here,work,store
from quarters import once

def change(source,shared):
    i=source.index("template<int Phase> struct phasevector")
    j=source.index("        static inline big_vector<std::array<point,3>> shear_roots;",i)
    body=source[i:j]
    body=once(body,"        phasevector(size_t n) {",f"""        point const* rotation;
        phasevector(size_t n,point const* table=roots.data()):rotation(table) {{""")
    body=once(body,"""        static constexpr point root(size_t n) {
            return roots[std::bit_width(n)];
        }""",f"""        point rotation_at(size_t k) const {{
            if constexpr(Phase=={shared})return rotation[k];
            else return roots[k];
        }}
        point root(size_t n) const {{return rotation_at(std::bit_width(n));}}""")
    for old,new in [("static void exec_on_eval(","void exec_on_eval("),("static void exec_on_evals(","void exec_on_evals("),
                    ("roots[4]","rotation_at(4)"),("roots[log_n+5-log_length]","rotation_at(log_n+5-log_length)")]:
        assert old in body
        body=body.replace(old,new)
    return source[:i]+body+source[j:]

for base in ("billion-packed-cubic","billion-packed-one-pass"):
    s=change((work/(base+".cpp")).read_text(),8)
    s=once(s,"phasevector<9> z(0),w(0);",
           "phasevector<8> z(0,phasevector<9>::roots.data()),w(0,phasevector<9>::roots.data());")
    store(base+"-phase-table",s)

regular=change((here/"regular-bounded-packed.cpp").read_text(),4)
mark="    phasevector<phase> x(0),y(0);"
for name,which in [("nonzero","phase==0?0:4"),("opposite","phase==6?4:phase")]:
    src=once(regular,mark,f"""    constexpr int kernel={which};
    auto table=phasevector<phase>::roots.data();
    phasevector<kernel> x(0,table),y(0,table);""")
    store("regular-phase-table-"+name,src)
