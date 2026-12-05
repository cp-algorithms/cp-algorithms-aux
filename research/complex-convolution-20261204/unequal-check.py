"""Check overlap-add at the length and dispatch boundaries against the official CRT solver."""
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile

from measure import catalog, hash_file, here, seed_so, tasks, work


def main():
    name = sys.argv[1]
    executable = work / name
    data = catalog / tasks["billion"]
    oracle = data / "sol/correct"
    prime = 1_000_000_007
    rng = random.Random(1242207)
    sizes = [(63, 131072), (64, 131072), (1000, 131071), (1000, 131072),
             (131072, 1000), (2048, 131072), (2049, 131072), (524288, 1000),
             (1000, 400207), (2048, 6145 * 23), (2048, 6145 * 23 + 1)]
    records = []
    with tempfile.TemporaryDirectory() as directory:
        directory = Path(directory)
        source, expected, got = [directory / f for f in ("input", "reference", "actual")]
        for i, (n, m) in enumerate(sizes):
            def values(count):
                if i % 3 == 0:
                    return [rng.randrange(prime) for _ in range(count)]
                if i % 3 == 1:
                    return [prime - rng.randrange(1, 18) for _ in range(count)]
                v = [0] * count
                for j in (0, 1, count // 2, count - 1, *range(6143, count, 6145)):
                    if j < count:
                        v[j] = rng.randrange(1, prime)
                return v
            with source.open("w") as f:
                print(n, m, file=f)
                for count in (n, m):
                    print(" ".join(map(str, values(count))), file=f)
            options = dict(os.environ, LD_PRELOAD=str(seed_so), LC_FFT_SEED=str(1242207+i))
            for exe, dest, env in [(oracle, expected, None), (executable, got, options)]:
                with source.open("rb") as fin, dest.open("wb") as fout:
                    subprocess.run([exe], stdin=fin, stdout=fout, env=env, check=True, timeout=90)
            subprocess.run([data / "checker", source, got, expected], capture_output=True, check=True)
            records.append(dict(n=n, m=m, coefficients=n+m-1, input=hash_file(source),
                                reference_output=hash_file(expected), candidate_output=hash_file(got)))
    dest = here / (name + "-unequal-boundaries.json")
    with dest.open("x") as f:
        json.dump(dict(source=hash_file(work / (name + ".cpp")), binary=hash_file(executable),
                       oracle=hash_file(oracle), cases=records), f, indent=2)
    print(len(records), "independent products,", sum(r["coefficients"] for r in records), "coefficients")


if __name__ == "__main__":
    main()
