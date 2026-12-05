"""Exercise short reads, the block boundary and fresh dense products on the normal entry point."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile

from measure import catalog, tasks, work, here, seed_so, hash_file


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("tag", choices=tasks)
    parser.add_argument("variant")
    parser.add_argument("--gcc152",action="store_true")
    parser.add_argument("--report",help="Filename stem used to retain a separate build's results")
    args = parser.parse_args()
    p = 1000000007 if args.tag == "billion" else 998244353
    ref = catalog / tasks[args.tag] / "sol/correct"
    exe = work/"gcc152"/(args.variant+"-znver3") if args.gcc152 else work/args.variant
    rng = random.Random(1242206)
    env = dict(os.environ, LC_FFT_SEED="1242206", LD_PRELOAD=str(seed_so))
    short = [(n, 29-n) for n in range(1, 29)]
    large = [(25599, 7), (25600, 8), (25601, 9), (51199, 101), (997, 65537),
             (65536,65536), (65537,65541), (262144,262144), (524288,524288)]
    records = []
    with tempfile.TemporaryDirectory(dir="/tmp") as td:
        filename = Path(td) / "input"
        for i,(n,m) in enumerate(short + large):
            def values(length):
                if i % 4 == 0: return [rng.randrange(10) for _ in range(length)]
                if i % 4 == 1: return [rng.randrange(100000000, min(p, 1000000000)) for _ in range(length)]
                if i % 4 == 2: return [rng.choice((0, 1, 99, 123456, p-1)) for _ in range(length)]
                return [rng.randrange(p) for _ in range(length)]
            a, b = values(n), values(m)
            if i >= len(short):
                # Include mixed-width transitions exactly at the staging boundary.
                for v in (a,b):
                    for k in (7, 8, 15, 16, 25598, 25599, 25600):
                        if k < len(v): v[k] = p-1
            sep = (b" ", b"\t", b"  ")[i % 3]
            def line(seq): return sep.join(str(x).encode() for x in seq)
            data = f"{n} {m}\n".encode() + line(a) + b"\n" + line(b) + (b"\n" if i % 2 else b"")
            if n*m <= 12000:
                expected = [0]*(n+m-1)
                for j,x in enumerate(a):
                    for k,y in enumerate(b): expected[j+k]=(expected[j+k]+x*y)%p
            else:
                filename.write_bytes(data)
                with filename.open("rb") as f:
                    proc = subprocess.run([ref], stdin=f, capture_output=True, check=True, timeout=60)
                expected = list(map(int, proc.stdout.split()))
            digest = None
            for mode in ("file","pipe") if i < len(short) or i == len(short)+2 else ("file",):
                if mode == "file":
                    filename.write_bytes(data)
                    with filename.open("rb") as f:
                        out = subprocess.run([exe], stdin=f, capture_output=True, env=env, check=True, timeout=60).stdout
                else:
                    out = subprocess.run([exe], input=data, capture_output=True, env=env, check=True, timeout=60).stdout
                assert list(map(int,out.split())) == expected, (args.variant,n,m,mode)
                digest = sha256(out).hexdigest()
            records.append(dict(n=n,m=m,input=sha256(data).hexdigest(),output=digest))
    dest=here/((args.report or args.variant)+"-independent.json")
    with dest.open("x") as f:
        json.dump(dict(source=hash_file(work/(args.variant+".cpp")),exe=hash_file(exe),reference=hash_file(ref),cases=records),f,indent=2)
    print(args.variant, len(records), "independent products passed", flush=True)


if __name__ == "__main__":
    main()
