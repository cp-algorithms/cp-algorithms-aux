"""Force ten-digit coefficients at formatter boundaries and check the complete bytes."""
import json
import os
import random
import subprocess
import tempfile
from pathlib import Path
from measure import catalog, here, work, hash_file, seed_so, tasks

p=1000000007
n=32768
data=catalog/tasks["billion"]
programs=["billion-low-words","billion-width-projection","billion-width-check"]
rows=[]
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)
    for i,k in enumerate([0,25599,25600,n-1,n,51199,2*n-2]):
        rng=random.Random(523991+i)
        a=[rng.randrange(1,p) for _ in range(n)]
        b=[rng.randrange(p) for _ in range(n)]
        start,end=max(0,k-n+1),min(n-1,k)
        c=sum(a[j]*b[k-j] for j in range(start,end+1))%p
        target=1000000000+i
        b[k-start]=(b[k-start]+(target-c)*pow(a[start],-1,p))%p
        inp,ans=root/"input",root/"answer"
        inp.write_text(f"{n} {n}\n"+" ".join(map(str,a))+"\n"+" ".join(map(str,b))+"\n")
        with inp.open("rb") as src,ans.open("wb") as dst:
            subprocess.run([data/"sol/correct"],stdin=src,stdout=dst,check=True)
        assert int(ans.read_bytes().split()[k])==target
        outputs=[]
        for name in programs:
            path=root/"out"
            with inp.open("rb") as src,path.open("wb") as dst:
                subprocess.run([work/name],stdin=src,stdout=dst,check=True,
                               env=dict(os.environ,LD_PRELOAD=str(seed_so),LC_FFT_SEED=str(3911+i)))
            subprocess.run([data/"checker",inp,path,ans],capture_output=True,check=True)
            outputs.append(hash_file(path))
        assert len(set(outputs))==1
        rows.append(dict(index=k,value=target,input=hash_file(inp),reference=hash_file(ans),bytes=outputs[0]))
with (here/"low-width-oracle.json").open("x") as f:
    json.dump(dict(cases=rows,sources={k:hash_file(work/(k+".cpp")) for k in programs}),f,indent=2)
print(len(rows),"positions,",len(rows)*(2*n-1),"coefficients, both output paths match the public FFT byte for byte")
