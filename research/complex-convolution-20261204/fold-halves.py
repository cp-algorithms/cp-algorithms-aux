"""Compute all four streaming remainders from one locally generated power table."""
from prepare import here, store
from quarters import once

source=(here/"billion-low-words.cpp").read_text()
mark="\n}\n\nnamespace centered {"
source=once(source,mark,"\n"+(here/"fold-halves.hpp").read_text()+mark)
mark="""    answer.resize(2*n-1);
    if(!product_check::certified(a,b,answer)) return false;"""
source=once(source,mark,"""    if(!product_check::certified_halves(a,b,answer))return false;
    answer.resize(2*n-1);""")
store("billion-low-fold-halves",source)
