"""Ten-digit outputs at chosen positions of full-size and padded cubic products, against the reference solution."""
import json, os, subprocess, sys, tempfile
from hashlib import sha256
from pathlib import Path
import numpy as np
from measure import catalog, tasks, work, here, seed_so, hash_file

name = sys.argv[1]
p = 1000000007
exe = work / "gcc152" / (name + "-znver3")
ref = catalog / tasks["billion"] / "sol/correct"
rng = np.random.default_rng(61206)
rows = []
with tempfile.TemporaryDirectory() as d:
    inp = Path(d) / "input"
    for n, m, where in [(524288, 524288, "first"), (524288, 524288, "last"), (463046, 412907, "first"), (463046, 412907, "last"), (524288, 524288, "none")]:
        a, b = rng.integers(1, p, n), rng.integers(1, p, m)
        target = 1000000005
        if where == "first": b[0] = target * pow(int(a[0]), -1, p) % p
        if where == "last": b[-1] = target * pow(int(a[-1]), -1, p) % p
        with inp.open("wb") as f:
            f.write(f"{n} {m}\n".encode())
            for v in (a, b): f.write((" ".join(map(str, v.tolist())) + "\n").encode())
        def run(binary):
            env = dict(os.environ, LD_PRELOAD=str(seed_so), LC_FFT_SEED="61206")
            with inp.open("rb") as f:
                return subprocess.run([binary], stdin=f, capture_output=True, check=True, timeout=60, env=env).stdout
        expected = np.fromstring(run(ref), dtype=np.int64, sep=" ")
        got = np.fromstring(run(exe), dtype=np.int64, sep=" ")
        assert np.array_equal(got, expected), (n, m, where)
        wide = int(np.count_nonzero(expected >= 10**9))
        assert (wide > 0) == (where != "none")
        rows.append(dict(n=n, m=m, where=where, ten_digit_outputs=wide, reference=sha256(expected.tobytes()).hexdigest()))
        print(n, m, where, wide, "ok", flush=True)
with (here / (name + "-wide.json")).open("x") as out:
    json.dump(dict(cases=rows, binary=hash_file(exe), source=hash_file(work / (name + ".cpp"))), out, indent=1)
