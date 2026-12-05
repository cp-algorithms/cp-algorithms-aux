"""Alternate cubic kernels on the same coefficients with numerical errors kept in the report."""
from collections import defaultdict
import argparse
import fcntl
import json
import os
import random
from statistics import median
import subprocess
import sys
import tempfile
from time import monotonic_ns
import numpy as np
from measure import here,work,catalog,tasks,hash_file,seed_so
parser=argparse.ArgumentParser()
parser.add_argument("name")
parser.add_argument("variants",nargs="+")
parser.add_argument("--cases",default="max_random_00,max_random_01,max_ans_zero_00,fft_killer_00,fft_killer_01")
args=parser.parse_args()
name,variants,cases=args.name,args.variants,args.cases.split(",")
data=catalog/tasks["regular" if variants[0].startswith("regular-") else "billion"]
manifest=json.loads((data/"hash.json").read_bytes())
rows=[]
os.sched_setaffinity(0,{4})
with (work/"benchmark.lock").open("a") as lock,tempfile.TemporaryDirectory(dir="/tmp") as temp:
    fcntl.flock(lock,fcntl.LOCK_EX)
    for ci,c in enumerate(cases):
        src=data/"in"/(c+".in");ref=data/"out"/(c+".out")
        assert hash_file(src)==manifest[src.name] and hash_file(ref)==manifest[ref.name]
        expected=np.fromfile(ref,dtype=np.int64,sep=" ")
        first={};bad={}
        for rep in range(8):
            shift=(ci+rep//2)%len(variants);order=variants[shift:]+variants[:shift]
            if rep%2:order.reverse()
            for v in order:
                path=os.path.join(temp,"out")
                with src.open("rb")as inp,open(path,"wb")as out:
                    start=monotonic_ns()
                    proc=subprocess.run([work/v],stdin=inp,stdout=out,stderr=subprocess.PIPE,check=True,
                                        env=dict(os.environ,LC_FFT_SEED=str(77122+rep),LD_PRELOAD=str(seed_so)))
                    elapsed=(monotonic_ns()-start)/1e6
                from pathlib import Path
                digest=hash_file(Path(path))
                if v not in first:
                    actual=np.fromfile(path,dtype=np.int64,sep=" ")
                    assert len(actual)==len(expected)
                    bad[v]=int(np.count_nonzero(actual!=expected));first[v]=digest
                assert digest==first[v],(c,v)
                rows.append(dict(case=c,variant=v,rep=rep,ms=elapsed,wrong=bad[v]))
        print(c,[(v,bad[v],round(median(x["ms"]for x in rows if x["case"]==c and x["variant"]==v),2))for v in variants],flush=True)
with (here/(name+".json")).open("x")as f:
    json.dump(dict(sources={v:hash_file(work/(v+".cpp"))for v in variants},programs={v:hash_file(work/v)for v in variants},samples=rows),f)
