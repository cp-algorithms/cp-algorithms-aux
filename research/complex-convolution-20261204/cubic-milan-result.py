"""Read Slurm accounting and, on success, hash and compare every paired result."""
import collections
import gzip
import json
import re
import subprocess
import sys
from statistics import median
from measure import here,hash_file

receipt_file=here/"cubic-milan-resolved-job.json"
if not receipt_file.exists():receipt_file=here/"cubic-milan-job.json"
packed=sys.argv[1:]==["--packed"]
three=sys.argv[1:]==["--three"]
blocks=sys.argv[1:]==["--three-blocks"]
signs=sys.argv[1:]==["--signs"]
low_words=sys.argv[1:]==["--low-words"]
half_weights=sys.argv[1:]==["--half-weights"]
if packed:receipt_file=here/"packed-cubic-milan-job.json"
if three:receipt_file=here/"three-cubic-milan-job.json"
if blocks:receipt_file=here/"blocked-cubic-milan-job.json"
if signs:receipt_file=here/"signs-cubic-milan-job.json"
if low_words:receipt_file=here/"low-words-milan-job.json"
if half_weights:receipt_file=here/"half-weights-milan-job.json"
receipt=json.loads(receipt_file.read_text())
job,path=receipt["job"],receipt["directory"]
assert job.isdecimal() and re.fullmatch("/cluster/scratch/okulkov/lc-fft-cubic-20261204-[0-9a-f]{12}",path)
def remote(command):
    run=subprocess.run(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=8","-o","ConnectionAttempts=1",
                        "euler",command],capture_output=True,timeout=60)
    if run.returncode:raise SystemExit(run.stderr.decode()+run.stdout.decode())
    return run.stdout
state=remote(f"sacct -n -P -X -j {job} --format=JobIDRaw,State,ExitCode,Elapsed,NodeList").decode().strip()
print(state,flush=True)
if not state or state.split("|")[1] in {"RUNNING","PENDING","COMPLETING","CONFIGURING"}:raise SystemExit()
assert state.split("|")[1:3]==["COMPLETED","0:0"],state
prefix="three-cubic-milan" if three else "packed-cubic-milan" if packed else "cubic-milan"
if blocks:prefix="blocked-cubic-milan"
if signs:prefix="signs-cubic-milan"
if low_words:prefix="low-words-milan"
if half_weights:prefix="half-weights-milan"
archive=here/(prefix+"-"+job+".json.gz")
count=48 if packed else 17
candidate="billion-packed-cubic" if packed else "billion-cubic-split-verified-batched"
baselines=["421601","billion-cubic-split-verified-batched" if packed else "billion-bounded"]
if three:
    candidate="billion-packed-cubic-three"
    baselines=["billion-packed-cubic"]
if blocks:
    candidate="billion-packed-cubic-three-blocks-all"
    baselines=["billion-packed-cubic","billion-packed-cubic-three"]
pairs=[(baseline,candidate) for baseline in baselines]
if signs:
    pairs=[("billion-packed-cubic",v) for v in ("billion-packed-one-pass","billion-packed-left-once","billion-packed-both-signs")]
if low_words:
    pairs=[("billion-packed-cubic",v) for v in ("billion-low-words","billion-low-words-sequential")]
if half_weights:
    pairs=[("billion-low-words",v) for v in ("billion-half-embedding-inverse","billion-half-static-weights")]
programs={name for pair in pairs for name in pair}
if not archive.exists():
    raw=remote(f"cd {path} && cat result-{job}.json")
    parsed=json.loads(raw);assert parsed["job"]==job and len(parsed["samples"])==count*16*len(programs)
    with archive.open("xb")as out:out.write(gzip.compress(raw,mtime=0))
run=json.loads(gzip.decompress(archive.read_bytes()))
samples=run["samples"];cases={s["case"]for s in samples}
assert len(cases)==count and {s["program"]for s in samples}==programs
groups=collections.defaultdict(list)
for s in samples:groups[s["batch"],s["case"],s["rep"],s["program"]].append(s["wall_ms"])
assert len(groups)==2*count*4*len(programs) and all(len(v)==2 for v in groups.values())
general=sorted({"max_random_00","max_random_01","max_ans_zero_00",*(f"fft_killer_{i:02d}" for i in (0,1,3,5,7,9))})
report={}
for batch in ["first","reverse"]:
    report[batch]={}
    for baseline,candidate in pairs:
        def saved(case,rep):
            return median(groups[batch,case,rep,baseline])-median(groups[batch,case,rep,candidate])
        gains={case:median(saved(case,i)for i in range(4)) for case in sorted(cases)}
        maxima=[max(median(groups[batch,c,i,baseline])for c in cases)-max(median(groups[batch,c,i,candidate])for c in cases)for i in range(4)]
        record=dict(by_case=gains,general_median=median(gains[k] for k in general),
                    faster_general=sum(gains[k]>0 for k in general),all_median=median(gains.values()),maxima_saved=maxima)
        label=candidate if signs or low_words or half_weights else baseline
        report[batch][label]=record
        print(batch,label,"general",round(record["general_median"],2),record["faster_general"],"/9",
              "random",[round(gains[c],2)for c in ["max_random_00","max_random_01"]],"max",[round(x,2)for x in maxima],flush=True)
result=dict(accounting=state,samples=len(samples),node=run["node"],cpu=run["cpu"],archive=hash_file(archive),comparisons=report)
target=here/(prefix+"-summary.json")
if target.exists():assert result==json.loads(target.read_text())
else:
    with target.open("x")as out:json.dump(result,out,indent=2)
