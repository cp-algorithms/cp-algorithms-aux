"""Check whether the split cubic loses precision specifically in its three-shear rotations."""
from prepare import work, store
from quarters import once


marker = "if(length>=shear_min<fixed>)run.template operator()<true>();else run.template operator()<false>();"
plain = "run.template operator()<false>();"
verify = "if(!product_check::certified(a,b,answer)) return false;"
for label, base in [
    ("split", "billion-cubic-split-control"),
    ("single", "billion-cubic-control-fold"),
]:
    source = (work/(base+".cpp")).read_text()
    before, phase = source.split("template<int Phase> struct phasevector")
    for mode, condition in [
        ("plain", plain),
        # Keep the old rotation on the real embedding, or just the largest stages.
        ("complex-plain", marker.replace("length>=", "Phase==2 && length>=")),
        ("top-shear", marker.replace("shear_min<fixed>", "(1u<<15)")),
    ]:
        code = before+"template<int Phase> struct phasevector"+once(phase, marker, condition)
        name = "billion-cubic-"+label+"-"+mode
        if label=="single" and mode=="plain":
            assert code==(work/"billion-cubic-plain-rotations.cpp").read_text()
            store(name+"-checked",once(code,"// Untimed-correctness and arithmetic-cost control.",verify))
        else:
            store(name,code)
