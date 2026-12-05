"""Time complete clients in alternating orders, with an official check for each output."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time

here = Path(__file__).resolve().parent
repo = here.parents[1]
work = repo / ".verify-helper/cache/lc-fft-20261204"
seed_so = repo / ".verify-helper/cache/lc-reclaim-20261202/goal22/three-output/seed.so"
catalog = Path.home() / ".cache/online-judge-tools/library-checker-problems/convolution"
tasks = {"regular": "convolution_mod", "large": "convolution_mod_large", "billion": "convolution_mod_1000000007"}


def hash_file(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("name")
    parser.add_argument("tag", choices=tasks)
    parser.add_argument("variants", help="comma-separated executable names")
    parser.add_argument("cases", help="comma-separated official case names, equal-max or all")
    parser.add_argument("--rounds", type=int, default=4)
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--gcc152", choices=["znver3","x86-64-v3"])
    args = parser.parse_args()
    data = catalog / tasks[args.tag]
    cases = sorted(p.stem for p in (data / "in").glob("*.in"))
    if args.cases == "equal-max":
        limit = (1 << 24) if args.tag == "large" else (1 << 19)
        selected = []
        for name in cases:
            with (data / "in" / (name + ".in")).open("rb") as f:
                if list(map(int, f.readline().split())) == [limit, limit]:
                    selected.append(name)
    else:
        selected = cases if args.cases == "all" else args.cases.split(",")
    assert set(selected) <= set(cases)
    variants = args.variants.split(",")
    executables = {v: (work / "gcc152" / (v+"-"+args.gcc152) if args.gcc152 else work / v) for v in variants}
    assert len(set(variants)) == len(variants)
    assert args.rounds > 0
    os.sched_setaffinity(0, {4})
    print(args.name, len(selected), "of", len(cases), "cases;", variants, flush=True)
    env = dict(os.environ, LD_PRELOAD=str(seed_so))
    meta = {"cpu": 4, "seed_so": hash_file(seed_so), "gcc": "15.2.0" if args.gcc152 else "15.3.0",
            "target": args.gcc152 or "znver3", "binaries": {v: hash_file(executables[v]) for v in variants},
            "sources": {v: hash_file(work / (v + ".cpp")) for v in variants}}
    manifest = json.loads((data / "hash.json").read_text())
    with (work / "benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        with tempfile.TemporaryDirectory(dir="/tmp") as directory, (here / (args.name + ".jsonl")).open("x") as log:
            temp = Path(directory) / "output"
            print(json.dumps({"meta": meta}), file=log, flush=True)
            for ci, case in enumerate(selected):
                inp = data / "in" / (case + ".in")
                ans = data / "out" / (case + ".out")
                assert hash_file(inp) == manifest[inp.name] and hash_file(ans) == manifest[ans.name]
                expected = {}
                for rep in range(args.rounds):
                    shift = (ci + rep // 2) % len(variants)
                    order = variants[shift:] + variants[:shift]
                    if bool(rep % 2) ^ args.reverse:
                        order.reverse()
                    seed = 20261204 + rep + ci * 101
                    for v in order:
                        with inp.open("rb") as fin, temp.open("wb") as fout:
                            start = time.monotonic_ns()
                            proc = subprocess.Popen([executables[v]], stdin=fin, stdout=fout, stderr=subprocess.PIPE,
                                                    env=dict(env, LC_FFT_SEED=str(seed)))
                            _, status, usage = os.wait4(proc.pid, 0)
                            elapsed = (time.monotonic_ns() - start) / 1e6
                            proc.returncode = os.waitstatus_to_exitcode(status)
                            stderr = proc.stderr.read()
                            proc.stderr.close()
                            if proc.returncode:
                                raise RuntimeError((case, v, proc.returncode, stderr[:400]))
                        digest = hash_file(temp)
                        if v not in expected:
                            checked = subprocess.run([data / "checker", inp, temp, ans], capture_output=True)
                            if checked.returncode:
                                raise ValueError((case, v, checked.stderr[:500]))
                            expected[v] = digest
                        assert digest == expected[v], (case, v, rep)
                        print(json.dumps(dict(case=case, variant=v, rep=rep, seed=seed, wall_ms=elapsed,
                                              user_ms=1000*usage.ru_utime, sys_ms=1000*usage.ru_stime,
                                              rss_kib=usage.ru_maxrss, output=digest)), file=log, flush=True)
                print(case, "checked", len(variants) * args.rounds, flush=True)


if __name__ == "__main__":
    main()
