"""Check both positions of a constant operand against direct dot products."""
from hashlib import sha256
import json
import random
import subprocess
from measure import here, work, hash_file

p = 998244353
exe = work/"gaussian-interval"
rng = random.Random(806418)
records = []
for n,m in [(64,64),(64,65),(70,512),(512,70),(521,1021),(65536,65519)]:
    for side in ("left","right","both"):
        for c in [0,1,p-1,427]:
            d = p-23
            a = [c]*n if side in ("left","both") else [rng.randrange(p) for _ in range(n)]
            b = [c if side=="right" else d]*m if side in ("right","both") else [rng.randrange(p) for _ in range(m)]
            src = f"{n} {m}\n{' '.join(map(str,a))}\n{' '.join(map(str,b))}\n".encode()
            product = list(map(int,subprocess.run([exe],input=src,capture_output=True,check=True,timeout=15).stdout.split()))
            assert len(product)==n+m-1
            if n*m<600000:
                for i in range(len(product)):
                    expected=sum(a[j]*b[i-j] for j in range(max(0,i-m+1),min(i+1,n))) % p
                    assert product[i]==expected
            else:
                # Independent difference identity checks every output, including the ends.
                u,width,scale=(b,n,c) if side in ("left","both") else (a,m,c)
                prev=0
                for i,x in enumerate(product):
                    change=(u[i] if i<len(u) else 0)-(u[i-width] if 0<=i-width<len(u) else 0)
                    assert (x-prev)%p == scale*change%p
                    prev=x
            records.append(dict(n=n,m=m,side=side,c=c,input=sha256(src).hexdigest()))
with (here/"interval-check.json").open("x") as f:
    json.dump(dict(source=hash_file(work/"gaussian-interval.cpp"),exe=hash_file(exe),cases=records),f,indent=2)
print("Verified",len(records),"constant and nonconstant operand pairs.")
