"""Unequal 2^20-point products on the padded cubic path, against the official reference solution.

Each shape runs normally and with verification entropy failing (which forces the restore-and-fallback path).
"""
import json, os, subprocess, sys, tempfile
from hashlib import sha256
from pathlib import Path
import numpy as np
from measure import catalog, tasks, work, here, seed_so, hash_file

name = sys.argv[1]
tag = sys.argv[2] if len(sys.argv) > 2 else "billion"
p = 998244353 if tag == "regular" else 1000000007
exe = work / "gcc152" / (name + "-znver3")
ref = catalog / tasks[tag] / "sol/correct"
fault = work.parent / "lc-reclaim-20261202/goal22/radix-verified/certificate-seed.so"
rng = np.random.default_rng(51206)
shapes = [(524288, 524288), (524288, 524288), (524288, 524288), (524288, 524288), (524288, 524288), (524288, 262146), (262146, 524288), (393217, 393217), (524287, 524288), (524288, 524287),
          (463046, 412907), (400000, 386433), (524288, 300000), (786370, 64)]
kinds = ["uniform", "top", "outlier", "alternating", "ramp"]
rows = []
with tempfile.TemporaryDirectory() as d:
    inp = Path(d) / "input"
    for i, (n, m) in enumerate(shapes):
        kind = kinds[i % len(kinds)]
        if kind == "uniform": a, b = rng.integers(0, p, n), rng.integers(0, p, m)
        elif kind == "top": a, b = np.full(n, p - 1), np.full(m, p - 1)
        elif kind == "alternating": a, b = np.resize([493826137, 997531], n), np.resize([926850217 % p, 1855903], m)
        elif kind == "ramp": a, b = np.arange(n, dtype=np.int64) * (p - 1) // (n - 1), (np.arange(m, dtype=np.int64) * (p - 1) // (m - 1))[::-1]
        else:
            a, b = np.full(n, 840000013 % p), np.full(m, 790000017 % p)
            a[3] = (a[3] - 800000011) % p; b[17] = (b[17] - 750000013) % p
        with inp.open("wb") as f:
            f.write(f"{n} {m}\n".encode())
            for v in (a, b): f.write((" ".join(map(str, v.tolist())) + "\n").encode())
        def run(binary, failing=False):
            env = dict(os.environ, LD_PRELOAD=str(seed_so), LC_FFT_SEED="51206")
            if failing:
                env["LD_PRELOAD"] += ":" + str(fault); env["LC_FFT_ENTROPY_FAULT"] = "1"
            with inp.open("rb") as f:
                out = subprocess.run([binary], stdin=f, capture_output=True, check=True, timeout=60, env=env).stdout
            return np.fromstring(out, dtype=np.int64, sep=" ")
        expected = run(ref)
        assert len(expected) == n + m - 1
        assert np.array_equal(run(exe), expected) and np.array_equal(run(exe, True), expected), (n, m, kind)
        rows.append(dict(n=n, m=m, kind=kind, input=hash_file(inp), reference=sha256(expected.tobytes()).hexdigest()))
        print(n, m, kind, "ok", flush=True)
with (here / (name + "-boundaries.json")).open("x") as out:
    json.dump(dict(cases=rows, binary=hash_file(exe), source=hash_file(work / (name + ".cpp")),
                   coefficients=sum(r["n"] + r["m"] - 1 for r in rows)), out, indent=1)
