"""Stack the composed half-block embeddings with the single cubic-field certificate."""
from prepare import here, store, work

base = (work / "billion-half-embedding-inverse.cpp").read_text()
cert = (work / "billion-block-certificate-64.cpp").read_text()
low = (here / "billion-low-words.cpp").read_text()
begin, end = "namespace product_check {", "\n}\n\nnamespace centered {"


def region(s):
    i = s.index(begin)
    return i, s.index(end, i)


i, j = region(base)
a, b = region(low)
assert base[i:j] == low[a:b]  # the embedding change leaves the verifier untouched
c, d = region(cert)
assert cert[:c] == low[:a] and cert[d:] == low[b:]
store("billion-stacked-half-certificate", base[:i] + cert[c:d] + base[j:])
