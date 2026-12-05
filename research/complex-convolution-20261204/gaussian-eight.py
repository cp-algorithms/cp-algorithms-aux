"""Use the eight integral Gaussian roots of (Y^4-1)(Y^4+4)."""
from prepare import here,work,store
from quarters import once

source=(here/"regular-bounded-packed.cpp").read_text()
table=(here/"cubic-fft.hpp").read_text()
table=table[table.index("struct weights {"):table.index("template<int operand>")]
kernel=(here/"gaussian-eight.hpp").read_text().replace("GAUSSIAN_WEIGHT_TABLE",table)
mark="bool dense_words(io::Reader& in, io::Writer& out, size_t n, size_t m)"
source=once(source,mark,kernel+"\n"+mark)
source=once(source,"if (!centered::multiply(a,b)) packed_fft::multiply",
            "if (!centered::multiply(a,b) && !gaussian_eight::multiply(a,b,length)) packed_fft::multiply")
for label,check in [("control",""),("verified","if(!product_check::certified(a,b,answer))return false;")]:
    store("regular-gaussian-disc-"+label,once(source,"GAUSSIAN_VERIFY",check))
