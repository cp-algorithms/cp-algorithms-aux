"""Runs on the Euler node: many interleaved launches per case, every output hashed."""
from hashlib import sha256
import json, os, platform, random, resource, shutil, subprocess, sys, time
from pathlib import Path

here = Path.cwd()
job = os.environ["SLURM_JOB_ID"]
model = next(s.split(":", 1)[1].strip() for s in Path("/proc/cpuinfo").read_text().splitlines() if s.startswith("model name"))
assert "EPYC 7763" in model
plan = json.loads(Path("run.json").read_text())
allowed = sorted(os.sched_getaffinity(0))
os.sched_setaffinity(0, {allowed[0]})
# Executables and libraries start from node memory, like a judge's local disk cache.
local = Path("/dev/shm") / ("okulkov-lc-" + job)
local.mkdir(mode=0o700)
try:
    shutil.copytree(Path("lib").resolve(), local / "lib")
    shutil.copytree("bin", local / "bin")
    shutil.copy(Path("seed.so").resolve(), local / "seed.so")
    loader = [str(local / "lib/ld-linux-x86-64.so.2"), "--inhibit-cache", "--library-path", str(local / "lib"),
              "--preload", str(local / "seed.so")]
    inputs = {}
    for tag, case in plan["cases"]:
        path = Path(plan["inputs"][tag]) / (case + ".in")
        if not path.is_file(): path = Path("extra") / tag / (case + ".in")
        data = path.read_bytes()
        assert sha256(data).hexdigest() == plan["input_hashes"][tag][case]
        inputs[tag, case] = data
    samples = []
    for rep in range(plan["rounds"]):
        order = [tuple(c) for c in plan["cases"]]
        random.Random(5120 + rep).shuffle(order)
        for tag, case in order:
            names = list(plan["programs"][tag])
            random.Random(977 * rep + len(case) + sum(map(ord, case))).shuffle(names)
            if rep % 2: names.reverse()
            for pos, name in enumerate(names):
                with os.fdopen(os.memfd_create("input"), "w+b", 0) as a, os.fdopen(os.memfd_create("output"), "w+b", 0) as b:
                    a.write(inputs[tag, case]); a.seek(0)
                    before = resource.getrusage(resource.RUSAGE_CHILDREN)
                    start = time.monotonic_ns()
                    done = subprocess.run([*loader, str(local / "bin" / name)], stdin=a, stdout=b, stderr=subprocess.PIPE,
                                          check=True, timeout=30, env={"LC_ALL": "C", "LC_FFT_SEED": str(5120 + rep)})
                    wall = (time.monotonic_ns() - start) / 1e6
                    after = resource.getrusage(resource.RUSAGE_CHILDREN)
                    b.seek(0)
                    assert not done.stderr and sha256(b.read()).hexdigest() == plan["outputs"][tag][case], (case, name)
                samples.append([rep, pos, tag, case, name, wall, (after.ru_utime - before.ru_utime) * 1e3,
                                (after.ru_stime - before.ru_stime) * 1e3, after.ru_minflt - before.ru_minflt])
        print(rep, len(samples), flush=True)
finally:
    shutil.rmtree(local, ignore_errors=True)
with Path("result-" + job + ".json").open("x") as f:
    json.dump(dict(job=job, node=platform.node(), model=model, kernel=platform.release(), cpu=allowed[0],
                   thp=Path("/sys/kernel/mm/transparent_hugepage/enabled").read_text().strip(),
                   columns=["rep", "pos", "tag", "case", "program", "wall_ms", "user_ms", "sys_ms", "minflt"],
                   samples=samples), f, separators=(",", ":"))
