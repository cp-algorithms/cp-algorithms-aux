"""Exercise both operand orders and degree boundaries against Library Checker's NTT."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from measure import catalog, hash_file, here, seed_so, tasks, work

parser = argparse.ArgumentParser()
parser.add_argument("variant")
parser.add_argument("--length",type=int)
parser.add_argument("--gcc152",action="store_true")
parser.add_argument("--report",help="Filename stem used to retain a separate build's results")
args = parser.parse_args()
length = args.length or int(args.variant.rsplit("-", 1)[1])
task = args.variant.split("-",1)[0]
assert task in ("large","regular")
data = catalog / tasks[task]
oracle = data / "sol/correct"
program = work/"gcc152"/(args.variant+"-znver3") if args.gcc152 else work/args.variant
prime = 998244353
threshold = 1 << (20 if task=="large" else 17)
step = length - 2048 + 1
multiple = step * ((threshold + step - 1) // step)
shapes = [(63, threshold), (threshold, 64), (1000, threshold - 1), (1000, threshold),
          (threshold, 2049), (multiple, 2048), (2048, multiple + 1),
          (multiple + 2046, 2048), (2048, multiple + 2051)]
results = []
with tempfile.TemporaryDirectory() as temp:
    inp, ans, actual = [Path(temp) / s for s in ("input", "expected", "actual")]
    for index, (n, m) in enumerate(shapes):
        rng = np.random.default_rng(38107 + index)
        def make_values(size):
            if index % 3 == 0:
                return rng.integers(prime, size=size, dtype=np.uint32)
            if index % 3 == 1:
                arr = prime - 1 - np.arange(size, dtype=np.uint32) % 3
                arr[step-1::step] = 1
                return arr
            arr = np.zeros(size, dtype=np.uint32)
            for start in [0, 1, step-2, step-1, step, step+1, size-1]:
                if start < size:
                    arr[start] = rng.integers(1, prime)
            return arr
        with inp.open("wb") as fout:
            fout.write(f"{n} {m}\n".encode())
            for size in (n, m):
                make_values(size).tofile(fout, sep=" ", format="%u")
                fout.write(b"\n")
        env = dict(os.environ, LD_PRELOAD=str(seed_so), LC_FFT_SEED=str(index + 38107))
        for exe, dest, env_used in ((oracle, ans, None), (program, actual, env)):
            with inp.open("rb") as fin, dest.open("wb") as fout:
                subprocess.run([exe], stdin=fin, stdout=fout, env=env_used, check=True, timeout=120)
        subprocess.run([data / "checker", inp, actual, ans], capture_output=True, check=True)
        results.append(dict(n=n,m=m,input=hash_file(inp),answer=hash_file(ans),actual=hash_file(actual)))
with (here / ((args.report or args.variant) + "-boundary.json")).open("x") as out:
    json.dump(dict(source=hash_file(work / (args.variant + ".cpp")), binary=hash_file(program),
                   reference=hash_file(oracle), cases=results), out, indent=2)
print(len(results), "products,", sum(v["n"]+v["m"]-1 for v in results), "coefficients", flush=True)
