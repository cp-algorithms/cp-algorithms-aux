"""Compare every judged case with the preceding 701 ms FFT and lc-opt."""
import json
from statistics import median
from measure import here
from judge import judge_io,save

name="large-centered-short"
latest=json.loads((here/"judge"/name/"result.json").read_bytes())
assert latest["status"]=="AC" and latest["tests_current"]
ids=[421615,latest["id"],409657]
old=json.loads((here/"judge/gaussian-interval/result.json").read_bytes())
competitor=json.loads((here/"opening.json").read_bytes())["problems"]["convolution_mod_large"]["Aiyiyi"]
sources=[old["source"],latest["source"],competitor["sha256"]]
data={}
from hashlib import sha256
for sid,source in zip(ids,sources,strict=True):
    d=judge_io.get("/submissions/"+str(sid));o=d["overview"]
    assert o["status"]=="AC" and o["is_latest"] and o["problem_name"]=="convolution_mod_large"
    assert o["user_name"]==("Aiyiyi" if sid==ids[-1] else "adamant")
    assert sha256(d["source"].encode()).hexdigest()==source
    rows=d["case_results"]
    assert all(r["status"]=="AC" for r in rows)
    cases={r["case"]:round(r["time"]*1000) for r in rows}
    assert len(cases)==len(rows)==54
    data[sid]=dict(ms=round(o["time"]*1000),source=source,cases=cases)
all_cases=set(data[ids[0]]["cases"])
assert all(set(x["cases"])==all_cases for x in data.values())
print("54 cases on each of 3 submissions",flush=True)
real=sorted(f"fft_killer_{i:02d}" for i in [2,4,6,8])
short=sorted(f"small_and_large_{i:02d}" for i in range(4))
broad=["max_random_00","max_random_01","max_ans_zero_00"]
other=sorted(all_cases-set(real+short+broad))
report={}
for group,cases in [("centered",real),("short",short),("broad",broad),("other",other)]:
    triples={c:[data[i]["cases"][c] for i in ids] for c in cases}
    gain=[a-b for a,b,_ in triples.values()]
    report[group]=dict(rows=triples,median_saved=median(gain),min_saved=min(gain),max_saved=max(gain),
                       faster=sum(x>0 for x in gain),tied=gain.count(0),slower=sum(x<0 for x in gain))
    print(group,len(cases),report[group]["median_saved"],"ms saved, range",min(gain),max(gain))
assert len(other)+len(real)+len(short)+len(broad)==54
save(here/"large-centered-short-judge.json",dict(ids=ids,headline=[data[i]["ms"] for i in ids],
     sha256=sources,checked=3*54,groups=report))
