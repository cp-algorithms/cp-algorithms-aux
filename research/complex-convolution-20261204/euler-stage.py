"""Pack GCC 15.2 Zen 3 binaries, submit one single-core EPYC 7763 job, later collect and summarize.

usage: euler-stage.py NAME launch TAG:PROGRAM[,PROGRAM...] [TAG:...] [--rounds N] [--cases all|key]
       euler-stage.py NAME collect
The first program of each tag is the baseline. Expected output hashes come from earlier official checks.
"""
import collections, gzip, io, json, re, subprocess, sys, tarfile
from hashlib import sha256
from statistics import median
from measure import here, work, hash_file, catalog, tasks

SSH = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8", "-o", "ConnectionAttempts=1", "euler"]
OLD = "/cluster/scratch/okulkov/lc-fft-reg-pair-20261204-e9f7123bb4a3"  # in/, lib/, seed.so, verified by job 23670037
REFERENCE = {"billion": ("low-words-official-zen", "billion-low-words"),
             "large": ("park-right-official-zen", "large-centered-short"),
             "regular": ("regular-short-words-gcc152-official", "regular-short-words-8192")}
name, mode = sys.argv[1:3]
assert re.fullmatch(r"[a-z0-9-]+", name)
receipt = here / (name + "-euler-job.json")


def launch(args):
    rounds, which, programs, extra = 24, "all", {}, []
    it = iter(args)
    for x in it:
        if x == "--rounds": rounds = int(next(it))
        elif x == "--cases": which = next(it)
        elif x == "--extra": extra = next(it).split(",")
        else:
            tag, names = x.split(":"); programs[tag] = names.split(",")
    old = json.loads((here / "milan-staging.json").read_text())["files"]
    files, cases, outputs, input_hashes = {}, [], {}, {}
    for tag, names in programs.items():
        log, ref = REFERENCE[tag]
        rows = [json.loads(s) for s in (here / (log + ".jsonl")).read_text().splitlines()[1:]]
        expected = {r["case"]: r["output"] for r in rows if r["variant"] == ref}
        official = json.loads((catalog / tasks[tag] / "hash.json").read_text())
        chosen = sorted(k[len(f"in/{tag}/"):-3] for k in old if k.startswith(f"in/{tag}/"))
        assert len(chosen) == (0 if tag == "large" else 17)  # no Large inputs are staged on Euler
        if which == "key": chosen = [c for c in chosen if c in ("fft_killer_07", "max_ans_zero_00", "max_random_00", "max_random_01")]
        outputs[tag] = {c: expected[c] for c in chosen}
        input_hashes[tag] = {c: official[c + ".in"] for c in chosen}
        assert all(old[f"in/{tag}/{c}.in"] == official[c + ".in"] for c in chosen)
        for c in extra:  # official cases outside the 17 already on Euler; sent with the packet
            path = catalog / tasks[tag] / "in" / (c + ".in")
            assert hash_file(path) == official[c + ".in"]
            files[f"extra/{tag}/{c}.in"] = path
            outputs[tag][c] = expected[c]; input_hashes[tag][c] = official[c + ".in"]
        cases += [[tag, c] for c in chosen + extra]
        for v in names: files["bin/" + v] = work / "gcc152" / (v + "-znver3")
    plan = dict(programs=programs, cases=cases, outputs=outputs, input_hashes=input_hashes, rounds=rounds,
                inputs={tag: f"{OLD}/in/{tag}" for tag in programs},
                binaries={k: hash_file(v) for k, v in files.items()},
                sources={k: hash_file(work / (k[4:] + ".cpp")) for k in files if k.startswith("bin/")})
    batch = f"""#!/bin/bash
#SBATCH --job-name=lc-fft-kernel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu={"8G" if "large" in programs else "2G"}
#SBATCH --time=00:15:00
#SBATCH --constraint=EPYC_7763
#SBATCH --no-requeue
#SBATCH --output=slurm-%j.log
set -euo pipefail
umask 077
cd "${{SLURM_SUBMIT_DIR:?}}"
sha256sum --quiet --check files.sha256
srun --ntasks=1 --cpus-per-task=1 --cpu-bind=cores /usr/bin/python3 -I euler-run.py
"""
    contents = {"euler-run.py": (here / "euler-run.py").read_bytes(), "run.json": json.dumps(plan, indent=1).encode(),
                "job.sbatch": batch.encode()}
    sums = {k: hash_file(v) for k, v in files.items()} | {k: sha256(v).hexdigest() for k, v in contents.items()}
    contents["files.sha256"] = "".join(f"{d}  {k}\n" for k, d in sorted(sums.items())).encode()
    key = sha256(contents["files.sha256"]).hexdigest()
    remote = f"/cluster/scratch/okulkov/lc-fft-kernel-20261205-{key[:12]}"
    packet = io.BytesIO()
    with tarfile.open(fileobj=packet, mode="w:gz", compresslevel=1) as t:
        for k, v in files.items(): t.add(v, arcname=k, recursive=False)
        for k, v in contents.items():
            hdr = tarfile.TarInfo(k); hdr.size = len(v); hdr.mode = 0o600; t.addfile(hdr, io.BytesIO(v))
    command = f"""set -eu
umask 077
mkdir {remote}
cd {remote}
tar -xzf -
ln -s -- {OLD}/lib {OLD}/seed.so .
sha256sum --check --quiet files.sha256
test -z "$(squeue --me --name=lc-fft-kernel --noheader)"
sbatch --parsable job.sbatch"""
    assert not receipt.exists()
    run = subprocess.run(SSH + [command], input=packet.getvalue(), capture_output=True, timeout=200)
    if run.returncode: raise SystemExit(run.stderr.decode() + run.stdout.decode())
    job = run.stdout.decode().strip().split(";")[0]
    assert job.isdecimal(), run.stdout
    with receipt.open("x") as f: json.dump(dict(job=job, directory=remote, manifest=key, plan=plan), f, indent=1)
    print(job, remote)


def collect():
    r = json.loads(receipt.read_text())
    job, path, plan = r["job"], r["directory"], r["plan"]
    archive = here / f"{name}-euler-{job}.json.gz"
    if not archive.exists():
        def remote(c):
            run = subprocess.run(SSH + [c], capture_output=True, timeout=120)
            if run.returncode: raise SystemExit(run.stderr.decode() + run.stdout.decode())
            return run.stdout
        state = remote(f"sacct -n -P -X -j {job} --format=JobIDRaw,State,ExitCode,Elapsed,NodeList").decode().strip()
        print(state, flush=True)
        if not state or state.split("|")[1] in {"RUNNING", "PENDING", "COMPLETING", "CONFIGURING"}: raise SystemExit()
        assert state.split("|")[1:3] == ["COMPLETED", "0:0"], state
        raw = remote(f"cat {path}/result-{job}.json")
        assert json.loads(raw)["job"] == job
        with archive.open("xb") as out: out.write(gzip.compress(raw, mtime=0))
    run = json.loads(gzip.decompress(archive.read_bytes()))
    groups = collections.defaultdict(dict)
    for rep, pos, tag, case, program, wall, user, sys_ms, minflt in run["samples"]:
        groups[tag, case, program][rep] = (wall, user, sys_ms, minflt)
    expected = sum(len(plan["programs"][t]) for t, _ in plan["cases"]) * plan["rounds"]
    assert len(run["samples"]) == expected
    summary = dict(job=job, node=run["node"], thp=run["thp"], samples=expected, archive=hash_file(archive), cases={})
    for tag, case in plan["cases"]:
        base, *others = plan["programs"][tag]
        b = groups[tag, case, base]
        row = {base: dict(median_wall=round(median(v[0] for v in b.values()), 3), min_wall=round(min(v[0] for v in b.values()), 3),
                          median_user=round(median(v[1] for v in b.values()), 3), median_sys=round(median(v[2] for v in b.values()), 3))}
        for o in others:
            g = groups[tag, case, o]
            paired = [b[i][0] - g[i][0] for i in b]
            row[o] = dict(paired_median_saved=round(median(paired), 3), faster=sum(x > 0 for x in paired),
                          median_wall=round(median(v[0] for v in g.values()), 3), min_wall=round(min(v[0] for v in g.values()), 3),
                          median_user=round(median(v[1] for v in g.values()), 3), median_sys=round(median(v[2] for v in g.values()), 3))
        summary["cases"][f"{tag}/{case}"] = row
        print(case, row[base]["median_wall"], *(f"{o.split('-', 1)[1]}: {row[o]['paired_median_saved']:+.2f} ({row[o]['faster']}/{len(b)})" for o in others))
    target = here / f"{name}-euler-summary.json"
    if not target.exists():
        with target.open("x") as f: json.dump(summary, f, indent=1)


if mode == "launch": launch(sys.argv[3:])
else: collect()
