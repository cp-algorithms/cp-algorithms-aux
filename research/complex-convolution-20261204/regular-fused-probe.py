"""Probe the fused and F_(p^2) checks: accept the exact cubic result, reject planted corruptions.
For the fused variants the corruption is planted before the answer word is folded."""
import json, os, subprocess, sys
import numpy as np
from prepare import here, store, work
from quarters import once
from measure import catalog, tasks, seed_so

hook_env = """    size_t probe_k=SIZE_MAX;
    if(const char* e=std::getenv("LC_CORRUPT")) probe_k=std::strtoull(e,nullptr,10)%(2*a.size()-1);
"""
verdict = """    {bool accepted=CHECK;
    std::fputs(accepted?"accepted\\n":"rejected\\n",stderr);
    if(!accepted) return false;}
"""
results = {}
for name in sys.argv[1].split(","):
    src = (work / (name + ".cpp")).read_text()
    start = src.index("namespace cubic_fft {")
    h, c = src[:start], src[start:]
    c = once(c, "    phasevector<2> l(0),m(0);\n", hook_env + "    phasevector<2> l(0),m(0);\n")
    if "fused" in name:
        c = once(c, "        // Fold the 32 words just stored", """        for(int k=0;k<4;++k){size_t o=(k%2*h+k/2*n)+i;
            if(probe_k>=o&&probe_k<o+8){auto& w=answer[probe_k];w=w+1==998244353?0:w+1;}}
        // Fold the 32 words just stored""")
        line = "    if(!pts.agree(fold_a.finish(),fold_b.finish(),fold_c.finish())) return false;\n"
        c = once(c, line, verdict.replace("CHECK", "pts.agree(fold_a.finish(),fold_b.finish(),fold_c.finish())"))
    else:
        line = "    if(!product_check::certified_with<product_check::extension_point>(a,b,answer)) return false;\n"
        c = once(c, line, "    if(probe_k!=SIZE_MAX){auto& w=answer[probe_k];w=w+1==998244353?0:w+1;}\n" +
                 verdict.replace("CHECK", "product_check::certified_with<product_check::extension_point>(a,b,answer)"))
    store(name + "-probe", h + c)
    exe = work / (name + "-probe")
    subprocess.run(["g++", "-O2", "-std=c++23", "-march=znver3", "-w", str(work / (name + "-probe.cpp")), "-o", str(exe)], check=True)
    data = catalog / tasks["regular"]
    rows = []
    for path in sorted((data / "in").glob("*.in")):
        with path.open("rb") as f: n, m = map(int, f.readline().split())
        if not (n + m - 1 > 786432 and max(n, m) <= 524288 and min(n, m) >= 64): continue
        want = np.fromfile(data / "out" / (path.stem + ".out"), dtype=np.int64, sep=" ")
        for corrupt in (None, 0, 5, n + m - 2, 262147, 524287, 524288, 700001, 1048574):
            env = dict(os.environ, LD_PRELOAD=str(seed_so), LC_FFT_SEED="1")
            if corrupt is not None: env["LC_CORRUPT"] = str(corrupt)
            with path.open("rb") as f: out = subprocess.run([exe], stdin=f, capture_output=True, env=env, check=True, timeout=60)
            verdicts = out.stderr.decode().split()
            ok = np.array_equal(np.fromstring(out.stdout, dtype=np.int64, sep=" "), want)
            rows.append(dict(case=path.stem, corrupt=corrupt, verdicts=verdicts, correct=bool(ok)))
            assert ok, (name, path.stem, corrupt)
    clean = [r for r in rows if r["corrupt"] is None]; bad = [r for r in rows if r["corrupt"] is not None]
    print(name, "clean", len(clean), "accepted", sum(r["verdicts"] == ["accepted"] for r in clean), "no cubic", sum(not r["verdicts"] for r in clean),
          "| corrupted", len(bad), "rejected", sum(r["verdicts"] == ["rejected"] for r in bad), "accepted", sum("accepted" in r["verdicts"] for r in bad))
    results[name] = rows
with (here / "regular-fused-probe.json").open("x") as f: json.dump(results, f, indent=1)
