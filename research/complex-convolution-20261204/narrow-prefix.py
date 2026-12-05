"""Use the measured coefficient bounds to lengthen the narrow path's prefix scan."""
from prepare import here,work,store
from quarters import once
s=(work/"billion-packed-cubic.cpp").read_text()
a=s.index("template<class Words> bool multiply(",s.index("namespace centered {"))
s=s[:a]+(here/"narrow-prefix.hpp").read_text()+"\n"+s[a:]
start=s.index("    for (size_t i = 0; i < n; i += 8) {",s.index("    uint32_t total = 0;",a+len((here/"narrow-prefix.hpp").read_text())))
for chunk in (64,256):
    specialized=f"""    if(!constant && ca==cb && uint64_t(ra.radius()+rb.radius())*{chunk}<prime)
        total=bounded_prefix<{chunk}>(a,b,answer,x,y,ca,cc);
    else """
    store("billion-packed-prefix-"+str(chunk),s[:start]+specialized+s[start:].lstrip(" "))
