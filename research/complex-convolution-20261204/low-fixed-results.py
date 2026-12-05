"""Collect the single Milan allocation and compare each task with its own controls."""
from collections import defaultdict
import gzip
import json
import re
import subprocess
import tarfile
from statistics import median
from measure import here, work, hash_file
from judge import report, save

prefix="low-fixed-milan"
receipt=report(prefix+"-job")
job,remote=receipt["job"],receipt["directory"]
assert job.isdecimal() and re.fullmatch(r"/cluster/scratch/okulkov/lc-fft-cubic-20261204-[0-9a-f]{12}",remote)
archive=here/(prefix+"-"+job+".json.gz")
if not archive.exists():
    command=f"""set -eu
cd {remote}
state=$(sacct -n -P -X -j {job} --format=JobIDRaw,State,ExitCode,Elapsed,NodeList)
printf '%s\n' "$state"
case "$state" in *'|COMPLETED|0:0|'*) cat result-{job}.json;; esac"""
    result=subprocess.run(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=8","-o","ConnectionAttempts=1",
                           "euler",command],capture_output=True,timeout=60)
    if result.returncode:raise SystemExit(result.stderr.decode()+result.stdout.decode())
    state,_,raw=result.stdout.partition(b"\n")
    state=state.decode()
    print(state,flush=True)
    if not state or state.split("|")[1] in {"PENDING","RUNNING","COMPLETING","CONFIGURING"}:raise SystemExit()
    assert state.split("|")[1:3]==["COMPLETED","0:0"],state
    parsed=json.loads(raw)
    assert parsed["job"]==job and len(parsed["samples"])==1008
    save(here/(prefix+"-accounting.json"),dict(state=state))
    with archive.open("xb") as f:f.write(gzip.compress(raw,mtime=0))
run=json.loads(gzip.decompress(archive.read_bytes()))
with tarfile.open(work/prefix/"packet.tar.gz") as t:plan=json.load(t.extractfile("run.json"))
rows=run["samples"]
data=defaultdict(list)
for r in rows:
    assert r["case"] in plan["cases"][r["tag"]] and r["program"] in plan["programs"][r["tag"]]
    data[r["tag"],r["batch"],r["rep"],r["case"],r["program"]].append(r["wall_ms"])
assert len(rows)==1008 and len(data)==504 and all(len(g)==2 for g in data.values())
result={}
for tag,variants in plan["programs"].items():
    baseline=variants[0]
    result[tag]={}
    for order in ["first","reverse"]:
        compare={}
        cases=sorted(plan["cases"][tag])
        for candidate in variants[1:]:
            def timed(rep,c,v):return median(data[tag,order,rep,c,v])
            gains={c:median(timed(i,c,baseline)-timed(i,c,candidate) for i in range(4)) for c in cases}
            maxima=[max(timed(i,c,baseline) for c in cases)-max(timed(i,c,candidate) for c in cases) for i in range(4)]
            compare[candidate]=dict(by_case=gains,maxima_saved=maxima)
            relevant=["fft_killer_07","max_ans_zero_00","max_random_00","max_random_01"] if tag=="billion" else cases
            print(tag,order,candidate,{c:round(gains[c],2) for c in relevant},flush=True)
        result[tag][order]=compare
save(here/(prefix+"-summary.json"),dict(job=job,accounting=report(prefix+"-accounting")["state"],
     node=run["node"],cpu=run["cpu"],model=run["model"],samples=len(rows),archive=hash_file(archive),comparisons=result))
