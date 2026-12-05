"""Send three GCC 15.2 programs and reuse the checked official corpus already on Euler."""
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
import tarfile
from measure import here,work,hash_file,catalog,tasks
from quarters import once

assert sys.argv[1:] in ([],["--resolved"],["--packed"],["--three"],["--three-blocks"],["--signs"],["--low-words"],["--low-fixed"],["--half-weights"])
resolved=bool(sys.argv[1:])
packed=sys.argv[1:]==["--packed"]
signs=sys.argv[1:]==["--signs"]
low_words=sys.argv[1:]==["--low-words"]
low_fixed=sys.argv[1:]==["--low-fixed"]
half_weights=sys.argv[1:]==["--half-weights"]
three=sys.argv[1:] in (["--three"],["--three-blocks"],["--signs"],["--low-words"],["--low-fixed"],["--half-weights"])
blocks=sys.argv[1:]==["--three-blocks"]
prefix="cubic-milan-resolved" if resolved else "cubic-milan"
if packed:prefix="packed-cubic-milan"
if three:prefix="three-cubic-milan"
if blocks:prefix="blocked-cubic-milan"
if signs:prefix="signs-cubic-milan"
if low_words:prefix="low-words-milan"
if low_fixed:prefix="low-fixed-milan"
if half_weights:prefix="half-weights-milan"
stage=work/prefix;stage.mkdir(exist_ok=True)
names=["421601","billion-bounded","billion-cubic-split-verified-batched"]
if packed:names=["421601","billion-cubic-split-verified-batched","billion-packed-cubic"]
if three:names=["billion-packed-cubic","billion-packed-cubic-three"]
if blocks:names.append("billion-packed-cubic-three-blocks-all")
if signs:names=["billion-packed-cubic","billion-packed-one-pass","billion-packed-left-once","billion-packed-both-signs"]
if low_words:names=["billion-packed-cubic","billion-low-words","billion-low-words-sequential"]
if low_fixed:names=["billion-low-words","billion-low-fixed-size","billion-low-fixed-roots"]
if half_weights:names=["billion-low-words","billion-half-embedding-inverse","billion-half-static-weights"]
old=json.loads((here/"milan-staging.json").read_text())
oldjob=json.loads((here/"milan-job.json").read_text())
assert oldjob["manifest"]==old["manifest"]
with tarfile.open(work/"milan/packet.tar.gz")as t: prior=json.load(t.extractfile("run.json"))
cases=prior["cases"]["billion"]
assert len(cases)==17
reference={r["case"]:r["output"] for r in (json.loads(s) for s in (here/"cubic-split-gcc152-official.jsonl").read_text().splitlines()[1:])}
for name,row in cases.items():
    row["outputs"]={v:(row["outputs"]["421601"] if v=="421601" else reference[name]) for v in names}
files={};build=[]
if three:
    logs=["packed-cubic-official-zen","cubic-three-official-zen"]
    if blocks:logs.append("cubic-three-blocks-official-zen")
    if signs:logs=["packed-signs-official-zen"]*len(names)
    if low_words:logs=["low-words-official-zen"]*len(names)
    if low_fixed:logs=["low-fixed-compare-official"]*len(names)
    if half_weights:logs=["low-words-official-zen","half-embedding-official-zen","half-static-official-zen"]
    for name,log in zip(names,logs,strict=True):
        checked=[json.loads(s) for s in (here/(log+".jsonl")).read_text().splitlines()[1:]]
        by_case={r["case"]:r["output"] for r in checked if r["variant"]==name}
        assert len(by_case)==48 and set(cases)<=set(by_case)
        for case,r in cases.items():
            assert r["outputs"][name]==by_case[case]
if packed:
    data=catalog/tasks["billion"]
    official=json.loads((data/"hash.json").read_bytes())
    log=(here/"packed-cubic-official-zen.jsonl").read_text().splitlines()
    checked=[json.loads(line) for line in log[1:]]
    assert len(checked)==48*len(names)
    for c in sorted({row["case"] for row in checked}):
        outputs={row["variant"]:row["output"] for row in checked if row["case"]==c}
        assert set(outputs)==set(names)
        if c in cases:
            assert cases[c]["outputs"]==outputs
        else:
            path=data/"in"/(c+".in")
            assert hash_file(path)==official[path.name]
            files["extra/billion/"+path.name]=path
            cases[c]=dict(input=official[path.name],outputs=outputs)
    assert len(cases)==48
programs={"billion":names}
all_cases={"billion":cases}
if low_fixed:
    short_names=["regular-short-words-8192","regular-short-long-buffer","409465"]
    programs["regular"]=short_names
    data=catalog/tasks["regular"]
    official=json.loads((data/"hash.json").read_bytes())
    checked=[json.loads(s) for s in (here/"low-fixed-short-official.jsonl").read_text().splitlines()[1:]]
    assert len(checked)==4*len(short_names)
    short={}
    for c in sorted({r["case"] for r in checked}):
        path=data/"in"/(c+".in")
        assert c.startswith("small_and_large_") and hash_file(path)==official[path.name]
        files["extra/regular/"+path.name]=path
        outputs={r["variant"]:r["output"] for r in checked if r["case"]==c}
        assert set(outputs)==set(short_names)
        short[c]=dict(input=official[path.name],outputs=outputs)
    all_cases["regular"]=short
for name in (v for group in programs.values() for v in group):
    exe=work/"gcc152"/(name+"-znver3")
    if name in ("421601","409465"):
        rec=next(b for b in prior["build"]["records"]if b["program"]==name and b["arch"]=="znver3")
    else:
        rec=json.loads((work/"gcc152"/(name+"-znver3-cost.json")).read_text())
        assert rec["returncode"]==0
    assert hash_file(exe)==rec["binary"] and hash_file(work/(name+".cpp"))==rec["source"]
    files["bin/"+name]=exe;build.append(rec)
runner=(here/"milan.py").read_text()
if resolved:runner=once(runner,'lib=here/"lib"','lib=(here/"lib").resolve()')
runner=once(runner,"assert len(names)==34",f"assert len(names)=={sum(map(len,all_cases.values()))}")
expected_samples=16*sum(len(programs[tag])*len(rows) for tag,rows in all_cases.items())
runner=once(runner,"assert len(samples)==1360",f"assert len(samples)=={expected_samples}")
if packed or low_fixed:
    runner=once(runner,'data=(here/"in"/tag/(c+".in")).read_bytes()',
                'path=here/"in"/tag/(c+".in")\n            if not path.is_file():path=here/"extra"/tag/(c+".in")\n            data=path.read_bytes()')
batch=once((here/"milan.sbatch").read_text(),"lc-fft-reg-pair","lc-fft-cubic")
batch=once(batch,"00:08:00","00:05:00")
run=dict(programs=programs,cases=all_cases,build=build)
contents={"milan.py":runner.encode(),"milan.sbatch":batch.encode(),"run.json":json.dumps(run,indent=2).encode()}
sums={k:v for k,v in old["files"].items()if k.startswith(("in/billion/","lib/")) or k=="seed.so"}
assert len([k for k in sums if k.startswith("in/")])==17
sums.update({k:hash_file(v) for k,v in files.items()})
sums.update({k:sha256(v).hexdigest() for k,v in contents.items()})
contents["files.sha256"]="".join(f"{d}  {k}\n"for k,d in sorted(sums.items())).encode()
key=sha256(contents["files.sha256"]).hexdigest()
packet=stage/"packet.tar.gz"
with tarfile.open(packet,"x:gz",compresslevel=1) as t:
    for k,v in files.items():t.add(v,arcname=k,recursive=False)
    for k,v in contents.items():
        hdr=tarfile.TarInfo(k);hdr.size=len(v);t.addfile(hdr,io.BytesIO(v))
with (here/(prefix+"-staging.json")).open("x")as out:
    json.dump(dict(directory="lc-fft-cubic-20261204-"+key[:12],reuse=oldjob["directory"],
                   manifest=key,packet=hash_file(packet),files=sums,build=build),out,indent=2)
print(key,packet.stat().st_size,flush=True)
