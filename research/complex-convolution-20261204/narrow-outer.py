"""Apply the previous wide solver's real boundary rotation to the narrow one-product FFT."""
from prepare import here,work,store
from quarters import once
s=(work/"billion-cubic-split-verified-batched.cpp").read_text()
i=s.index("    struct cvector {");j=s.index("        // Radix-64 out-of-cache pass",s.index("        void forward() {",i))
part=s[i:j]
for method in ("forward()","multiply(cvector const& t)"):
    mark=f"        void {method} {{"
    part=once(part,mark,"        template<bool skip_outer=false>\n"+mark)
assert part.count("if(part < n) {")==2
s=s[:i]+part.replace("if(part < n) {","if(!skip_outer && part < n) {")+s[j:]
prior=(here.parent/"complex-convolution-20261202/goal-22ms/centered-real/outer.hpp").read_text()
bounds=prior[:prior.index("// Use twice the field value")]
needle="template<class Words> bool multiply(Words& a, Words const& b) {"
s=once(s,needle,bounds+(here/"narrow-outer.hpp").read_text()+"\n"+needle)
mark="    const bool constant = !ra.radius() || !rb.radius();"
s=once(s,mark,mark+"""
    if(!constant && (std::countr_zero(n)&1) && n/2>=16*cvector::dot_tile)
        return multiply_outer(a,b,ca,cb);""")
store("billion-narrow-outer",s)
