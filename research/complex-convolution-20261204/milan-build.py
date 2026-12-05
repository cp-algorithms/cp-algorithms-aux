"""Run in the local GCC 15.2 image. The remote comparison uses these exact files."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess

src,out=Path("/inputs"),Path("/out")
assert subprocess.check_output(["g++","-dumpfullversion"],text=True).strip()=="15.2.0"
programs=["421601","billion-direct","421260","regular-direct","409465"]
flags=["-O2","-std=c++23","-DEVAL","-DONLINE_JUDGE"]
def compile_one(args):
    tag,arch=args
    cpp=src/(tag+".cpp")
    binary=out/(tag+"-"+arch)
    assert not binary.exists(),binary
    subprocess.run(["g++",*flags,"-march="+arch,str(cpp),"-o",str(binary)],check=True)
    print(tag,arch,flush=True)
    return dict(program=tag,arch=arch,source=sha256(cpp.read_bytes()).hexdigest(),binary=sha256(binary.read_bytes()).hexdigest())
targets=[(name,"znver3") for name in programs]+[(name,"x86-64-v3") for name in ("billion-direct","regular-direct")]
with ThreadPoolExecutor(max_workers=3) as pool:
    records=list(pool.map(compile_one,targets))
with (out/"regular-builds.json").open("x") as f:
    json.dump(dict(compiler="15.2.0",flags=flags,records=records),f,indent=2)
