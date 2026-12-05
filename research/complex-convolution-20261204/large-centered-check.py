"""Exercise the full-size candidate and both ways back to the original Gaussian solver."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from measure import here,work,catalog,tasks,seed_so,hash_file
from prepare import store
from quarters import once

release="--release" in sys.argv[1:]
args=[v for v in sys.argv[1:] if v!="--release"]
name="large-centered-short" if release else "large-checked-real-work"
diagnostic=name+"-diagnostic"
if args==["prepare"]:
    s=(work/(name+".cpp")).read_text()
    s=once(s,"if(!points) {a.resize(n);return false;}",
           'if(!points) {std::fputs("no entropy\\n",stderr);a.resize(n);return false;}')
    s=once(s,"    auto cz=product_check::fold_four(a,*points);",
           """    if(std::getenv("LC_FFT_FAULT"))a[n/3]=(a[n/3]+1)%prime;
    auto cz=product_check::fold_four(a,*points);""")
    s=once(s,"            std::memcpy(a.data(),backup.data(),backup.size());",
           '            std::fputs("rejected\\n",stderr);\n            std::memcpy(a.data(),backup.data(),backup.size());')
    s=once(s,"    return true;\n}\n}\n\ntemplate<bool plain>",
           '    std::fputs("accepted\\n",stderr);\n    return true;\n}\n}\n\ntemplate<bool plain>')
    store(diagnostic,s)
    sys.exit()
assert args==["run"]
fault=work.parent/"lc-reclaim-20261202/goal22/radix-verified/certificate-seed.so"
data=catalog/tasks["large"]
oracle=work/"check-large-centered"
rows=[]
env=dict(os.environ,LC_FFT_SEED="103046",LD_PRELOAD=str(seed_so))
def executable(tag):
    return work/"gcc152"/(tag+"-znver3") if release else work/tag
def run(candidate,inp,answer,check,out,case,mode):
    setting=env.copy()
    if mode=="no entropy":
        setting.update(LC_FFT_ENTROPY_FAULT="1",LD_PRELOAD=str(seed_so)+":"+str(fault))
    if mode=="fault":setting["LC_FFT_FAULT"]="1"
    with inp.open("rb") as source,out.open("wb") as target:
        v=subprocess.run([candidate],stdin=source,stdout=target,stderr=subprocess.PIPE,check=True,env=setting,timeout=60)
    if check:subprocess.run([data/"checker",inp,out,answer],stderr=subprocess.PIPE,check=True)
    result=v.stderr.decode().strip()
    if mode=="no entropy":assert result=="no entropy"
    if mode=="fault":assert result=="rejected"
    if candidate==executable(name):assert not result
    print(case,mode,result or "untraced",flush=True)
    return dict(case=case,mode=mode,binary=hash_file(candidate),trace=result,output=hash_file(out))
with tempfile.TemporaryDirectory(dir="/tmp") as td:
    tmp=Path(td);out=tmp/"out"
    for case in ("impulses","alternating"):
        inp=tmp/"input";ans=tmp/"answer"
        for form,path in [("input",inp),("answer",ans)]:
            with path.open("wb") as f:subprocess.run([oracle,case,form],stdout=f,check=True)
        ref=hash_file(ans);values=[]
        for exe,mode in [(name,"normal"),(diagnostic,"normal"),(diagnostic,"fault"),(diagnostic,"no entropy")]:
            row=run(executable(exe),inp,ans,not values,out,case,mode)
            if values:assert row["output"]==values[0]["output"],row
            row.update(expected=ref,input=hash_file(inp) if not values else values[0]["input"])
            values.append(row)
        rows.extend(values)
    reference={r["case"]:r["output"] for r in map(json.loads,(here/"large-interval-official.jsonl").read_text().splitlines()[1:])}
    for case in ("fft_killer_02","fft_killer_04","fft_killer_06","fft_killer_08","max_random_01"):
        inp=data/"in"/(case+".in")
        row=run(executable(diagnostic),inp,None,False,out,case,"normal")
        assert row["output"]==reference[case]
        rows.append(row)
report=dict(source=hash_file(work/(name+".cpp")),probe=hash_file(work/(diagnostic+".cpp")),
            oracle=hash_file(here/"check-large-centered.cpp"),checker=hash_file(data/"checker"),runs=rows)
target="large-centered-short-stress.json" if release else "large-centered-independent.json"
with (here/target).open("x") as f:json.dump(report,f,indent=2)
