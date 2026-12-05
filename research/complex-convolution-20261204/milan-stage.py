"""Pack exact GCC 15.2 binaries and full-size cases once. Run the launch separately."""
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import tarfile
from measure import here,work,seed_so,catalog,tasks,hash_file

stage=work/"milan"
stage.mkdir(exist_ok=True)
build=json.loads((work/"gcc152/regular-builds.json").read_bytes())
programs={"billion":["421601","billion-direct"],"regular":["421260","regular-direct","409465"]}
files={"milan.py":here/"milan.py","milan.sbatch":here/"milan.sbatch","seed.so":seed_so}
old=work.parent/"lc-reclaim-20261202/goal22/milan-comparison/verified"
oldbuild=json.loads((old/"build.json").read_bytes())
for path in (old/"lib").iterdir():
    key="lib/"+path.name
    assert hash_file(path)==oldbuild["files"][key]
    files[key]=path
for row in build["records"]:
    if row["arch"]=="znver3":
        p=work/"gcc152"/(row["program"]+"-znver3")
        assert hash_file(p)==row["binary"]
        files["bin/"+row["program"]]=p
cases={}
for tag,log in [("regular","regular-direct-maxima"),("billion","direct-billion-maxima")]:
    data=catalog/tasks[tag]
    refs=json.loads((data/"hash.json").read_text())
    rows=[r for r in map(json.loads,(here/(log+".jsonl")).read_text().splitlines()) if "case"in r]
    cases[tag]={}
    for case in sorted({r["case"] for r in rows}):
        path=data/"in"/(case+".in")
        assert hash_file(path)==refs[path.name]
        files[f"in/{tag}/{case}.in"]=path
        outputs={}
        for prog in programs[tag]:
            local="billion-direct-fixed" if prog=="billion-direct" else prog
            hs={r["output"] for r in rows if r["case"]==case and r["variant"]==local}
            assert len(hs)==1
            outputs[prog]=hs.pop()
        cases[tag][case]=dict(input=refs[path.name],outputs=outputs)
    assert len(cases[tag])==17
run={"programs":programs,"cases":cases,"build":build}
encoded=(json.dumps(run,indent=2)+"\n").encode()
hashes={n:hash_file(p) for n,p in files.items()}
hashes["run.json"]=sha256(encoded).hexdigest()
sums="".join(f"{digest}  {name}\n" for name,digest in sorted(hashes.items())).encode()
package=stage/"packet.tar.gz"
assert not package.exists()
with tarfile.open(package,"x:gz",compresslevel=1) as archive:
    for name,path in files.items():
        # Store the resolved runtime file, including libraries installed as symlinks.
        archive.add(path.resolve(),arcname=name,recursive=False)
    for name,content in [("run.json",encoded),("files.sha256",sums)]:
        info=tarfile.TarInfo(name)
        info.size=len(content)
        archive.addfile(info,io.BytesIO(content))
key=sha256(sums).hexdigest()
with (here/"milan-staging.json").open("x") as f:
    json.dump(dict(directory="lc-fft-reg-pair-20261204-"+key[:12],manifest=key,packet=hash_file(package),files=hashes),f,indent=2)
print(package,package.stat().st_size, "bytes; manifest",key)
