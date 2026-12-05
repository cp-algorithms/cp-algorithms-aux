"""Time a single GCC 15.2 build in a 1 GiB, single-core local container."""
import json
import hashlib
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

name,arch=sys.argv[1:3]
assert subprocess.check_output(["g++","-dumpfullversion"],text=True).strip()=="15.2.0"
src=Path("/inputs")/(name+".cpp")
mode=sys.argv[3:]
assert mode in ([],["release"],["repeat"])
suffix={(): "-cost",("release",):"",("repeat",):"-repeat"}[tuple(mode)]
exe=Path("/out")/(name+"-"+arch+suffix)
meta=Path("/out")/(name+"-"+arch+("-repeat-cost.json" if mode==["repeat"] else "-cost.json"))
assert not exe.exists() and not meta.exists()
start=time.monotonic()
result=subprocess.run(["g++","-O2","-std=c++23","-DEVAL","-DONLINE_JUDGE","-march="+arch,str(src),"-o",str(exe)],capture_output=True)
usage=resource.getrusage(resource.RUSAGE_CHILDREN)
report=dict(name=name,arch=arch,cpus=sorted(os.sched_getaffinity(0)),wall_s=time.monotonic()-start,
            cpu_s=usage.ru_utime+usage.ru_stime,rss_kib=usage.ru_maxrss,returncode=result.returncode,
            stderr=result.stderr.decode(errors="replace")[-2000:],source=hashlib.sha256(src.read_bytes()).hexdigest(),
            binary=hashlib.sha256(exe.read_bytes()).hexdigest() if exe.exists() else None)
with meta.open("x") as f: json.dump(report,f,indent=2)
print(report,flush=True)
sys.exit(result.returncode)
