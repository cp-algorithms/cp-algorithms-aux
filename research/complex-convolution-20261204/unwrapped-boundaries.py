"""Check tiled transform and short-tail cutoffs against the independent Large NTT."""
from pathlib import Path
import argparse
import json
import os
import subprocess
import tempfile

from measure import catalog, hash_file, here, seed_so, tasks, work

parser = argparse.ArgumentParser()
parser.add_argument("name", nargs="?", choices=["large-unwrapped", "large-unwrapped-release-input"], default="large-unwrapped")
name = parser.parse_args().name
task = catalog / tasks["large"]
oracle = task / "sol/correct"
program = work / "gcc152" / (name + "-znver3")
half, tile = 1 << 23, 1 << 18
shapes = [(half//2, half//2 + 1), (half//2 + 1, half//2 + 32),
          (half//2 + 9, half//2 + 25), (half - 1, half - 1),
          (3*tile - 1, 2*half - 3*tile + 2), (half + 1, half + 1)]
periods = [(998244352, 0, 997531), (493826137, 1855903),
           (998244352, 998244351), (86583718, 911660635, 3943, 31348)]


def write_operand(out, size, pattern):
    tokens = [f"{x} ".encode() for x in pattern]
    period = b"".join(tokens)
    # Interrupt the periodic sequences at tile boundaries and at each end.
    changes = sorted({k for k in (0, 1, tile-1, tile, size//2, size-2, size-1) if 0 <= k < size})
    start = 0
    for end in changes:
        count = end - start
        offset = start % len(tokens)
        until_aligned = min(count, (-offset) % len(tokens))
        out.write(b"".join(tokens[offset:offset+until_aligned]))
        count -= until_aligned
        turns, tail = divmod(count, len(tokens))
        while turns:
            run = min(turns, 131072)
            out.write(period * run)
            turns -= run
        out.write(b"".join(tokens[:tail]))
        out.write(str((end * 2654435761 + size) % 998244353).encode())
        out.write(b"\n" if end == size-1 else b" ")
        start = end + 1


rows = []
with tempfile.TemporaryDirectory() as tmp:
    inp, ref, actual = [Path(tmp) / item for item in ("input", "reference", "output")]
    for index, (n, m) in enumerate(shapes):
        with inp.open("wb") as out:
            out.write(f"{n} {m}\n".encode())
            write_operand(out, n, periods[index % len(periods)])
            write_operand(out, m, periods[(index+1) % len(periods)])
        with inp.open("rb") as fi, ref.open("wb") as fo:
            subprocess.run([oracle], stdin=fi, stdout=fo, check=True, timeout=120)
        expected = hash_file(ref)
        seeds = (10101, 483719) if index in (2, 3, 4) else (10101,)
        for seed in seeds:
            env = dict(os.environ, LD_PRELOAD=str(seed_so), LC_FFT_SEED=str(seed))
            with inp.open("rb") as fi, actual.open("wb") as fo:
                subprocess.run([program], stdin=fi, stdout=fo, env=env, check=True, timeout=60)
            subprocess.run([task/"checker", inp, actual, ref], check=True, capture_output=True, timeout=60)
            rows.append(dict(n=n, m=m, seed=seed, answer=expected, output=hash_file(actual)))
        print(n, m, len(seeds), "checked", flush=True)
with (here / (name + "-boundaries.json")).open("x") as out:
    json.dump(dict(source=hash_file(work/(name+".cpp")), binary=hash_file(program),
                   reference=hash_file(oracle), checker=hash_file(task/"checker"), cases=rows), out, indent=2)
