"""Adversarial full-size products for a checked candidate: normal run and with verification entropy failing."""
import importlib.util, json, sys, tempfile
from hashlib import sha256
from pathlib import Path
import numpy as np
from measure import catalog, tasks, work, here, hash_file

name = sys.argv[1]
source = (here / "cubic-stress.py").read_text()
cut = source.index("rows=[]")
argv, sys.argv = sys.argv, ["cubic-stress.py", "billion-half-embedding-inverse"]
scope = {}
exec(compile(source[:cut], "cubic-stress-head", "exec"), scope)  # operands(), run(), reference, raw
sys.argv = argv
checked = work / "gcc152" / (name + "-znver3")
n, rows = scope["n"], []
with tempfile.TemporaryDirectory() as d:
    inp = Path(d) / "input"
    for case in ["uniform", "autocorrelation", "one-outlier", "alternating", "ramp", "narrow-bands"]:
        a, b = scope["operands"](case)
        with inp.open("wb") as f:
            f.write(f"{n} {n}\n".encode())
            for v in (a, b): f.write((" ".join(map(str, v.tolist())) + "\n").encode())
        expected = scope["run"](scope["reference"], inp)
        guesses = scope["run"](scope["raw"], inp)
        result = scope["run"](checked, inp)
        disabled = scope["run"](checked, inp, True)
        assert len(expected) == 2 * n - 1
        assert np.array_equal(result, expected) and np.array_equal(disabled, expected), case
        rows.append(dict(case=case, n=n, input=hash_file(inp), reference=sha256(expected.tobytes()).hexdigest(),
                         raw_wrong=int(np.count_nonzero(guesses != expected)), checked_wrong=0, entropy_failure_wrong=0))
        print(case, rows[-1]["raw_wrong"], flush=True)
with (here / (name + "-stress.json")).open("x") as out:
    json.dump(dict(cases=rows, raw=scope["raw"].name, binary=hash_file(checked), source=hash_file(work / (name + ".cpp"))), out, indent=2)
