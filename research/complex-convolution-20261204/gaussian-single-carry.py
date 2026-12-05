"""Use one exact carry after including the random offset in each lattice quotient."""
from fractions import Fraction
from prepare import here, work, store
from quarters import once

p=998244353
for large,lo,hi,head in [(31348,33,30427,1),(3943,4,4647,Fraction(1,8))]:
    errors=[head*h+Fraction(lo*l+hi*h,2**20)-Fraction(large*(2**15*h+l),p)
            for h in (0,(p-1)>>15) for l in (0,32767)]
    # Truncating the random fraction before adding it changes the difference
    # from the exact random term by less than 2^-20 + 1/p.
    assert max(errors)+Fraction(1,p)<Fraction(1,32)
    assert min(errors)-Fraction(1,2**20)-Fraction(1,32)>-1
    print(large, float(min(errors)),float(max(errors)))
kernel=(here/"gaussian-single-carry.hpp").read_text()
old=(here/"gaussian-word-lift.hpp").read_text()+(here/"gaussian-word-center.hpp").read_text()
for tag in ("regular","large"):
    s=(work/(tag+"-gaussian-words-centered.cpp")).read_text()
    s=once(s,old,kernel)
    s=once(s,"gaussian_word_center(","gaussian_carry_lift(")
    store(tag+"-gaussian-carry",s)
