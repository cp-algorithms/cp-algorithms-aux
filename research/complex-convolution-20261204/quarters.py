"""Keep the original lift and compare two schedules for the final complex products."""
from prepare import published, store, work


def once(s, old, new):
    assert s.count(old) == 1, old
    return s.replace(old, new)


def common_phase(source):
    # Complex conjugation sends x^h = -i to x^h = i. Conjugate the two
    # inputs while forming them and undo the conjugation in interpolation.
    s = once(source, "upper[k+j]=u-vi(v);", "upper[k+j]=conj(u-vi(v));")
    s = once(s, "work[k+j]=lo[j]-vi(hi[j]);", "work[k+j]=conj(lo[j]-vi(hi[j]));")
    s = once(s, "multiply_quarter<6>(upper,work);", "multiply_quarter<2>(upper,work);")
    s = once(s, "(lower[j]+upper[j])*half_scale", "(lower[j]+conj(upper[j]))*half_scale")
    s = once(s, "vi(upper[j]-lower[j])*half_scale", "vi(conj(upper[j])-lower[j])*half_scale")
    return s


def blocked(s):
    return once(s, "x.forward(); y.forward(); x.multiply(y);", """if (x.size() >= (1u << 16)) x.product_blocks(y);
    else { x.forward(); y.forward(); x.multiply(y); }""")


def regular_quarters(billion):
    arithmetic = billion[:billion.index("// lib/io/bulk32.hpp\n")]
    arithmetic = arithmetic.replace("1000000007", "998244353")
    # For the Gaussian prime p, u=(a,b), v=(b,-a) have squared norm p.
    # The common rounding noise gives the hexagon ±u, ±v, ±(u+v).
    # Opposite imaginary signs keep |im| <= max(|a|,|b|) < 32768.
    arithmetic = once(arithmetic, "if(d == 1) {a2 = b; b2 = -a;}", """if(d == 1) {
                a2 = b; b2 = -a;
                if (int64_t(b) * b2 > 0) { a2 = -a2; b2 = -b2; }
            }""")
    shared = (work / "regular-matched.cpp").read_text()
    return arithmetic + shared[shared.index("// lib/io/fixed32.hpp\n"):]


if __name__ == "__main__":
    original = published("convolution_mod_1000000007", "adamant")
    store("billion-conjugate", common_phase(original))
    store("billion-quarter-blocked", blocked(original))
    store("billion-conjugate-blocked", blocked(common_phase(original)))
    regular = regular_quarters(original)
    store("regular-quarters", regular)
    store("regular-conjugate", common_phase(regular))
