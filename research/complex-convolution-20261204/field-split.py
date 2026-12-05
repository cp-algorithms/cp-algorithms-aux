"""Compare four degrees of field factorization with the same Gaussian FFT leaves."""
from prepare import work,here,store
from quarters import once

src=(work/"regular-bounded-packed.cpp").read_text()
a=src.index("namespace packed_fft {")
b=src.index("bool dense_words(",a)
src=src[:a]+(here/"field-split.hpp").read_text()+"\n"+src[b:]
for levels in [2,4,6,8]:
    name="regular-field"+str(2**levels)
    code=once(src,"packed_fft::multiply<998244353>(a,b,length);",
              f"gaussian_blocks::multiply(a,b,length,{levels});")
    store(name,code)
