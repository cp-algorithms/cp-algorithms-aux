"""Compare all public Large case times and memory against both previous solvers."""
from hashlib import sha256
from judge import here, judge_io, report, save

old = report("judge/large-centered-short/result")
new = report("judge/large-unwrapped-release-input/result")
record = report("opening")["problems"]["convolution_mod_large"]["Aiyiyi"]
runs = [(old["id"], old["source"]), (new["id"], new["source"]), (record["id"], record["sha256"])]
cases = {}
overview = []
for sid, digest in runs:
    data = judge_io.get("/submissions/"+str(sid))
    r = data["overview"]
    assert r["id"] == sid and r["problem_name"] == "convolution_mod_large" and r["status"] == "AC" and r["is_latest"]
    assert sha256(data["source"].encode()).hexdigest() == digest
    by_case = {v["case"]: v for v in data["case_results"]}
    assert len(by_case) == len(data["case_results"]) == 54 and set(by_case) == set(old["cases"])
    overview.append(dict(id=sid, ms=round(1000*r["time"]), memory_bytes=r["memory"], sha256=digest))
    for c, v in by_case.items():
        assert v["status"] == "AC"
        cases.setdefault(c, []).append(dict(ms=round(1000*v["time"]), memory_bytes=v.get("memory")))
save(here/"unwrapped-judge.json",dict(overview=overview, checked=3*54, cases=cases))
print([(r["id"], r["ms"], round(r["memory_bytes"]/2**20,1)) for r in overview])
for case in ["random_00","random_01","max_random_00","max_random_01","max_ans_zero_00"]:
    print(case, [(r["ms"],r["memory_bytes"]) for r in cases[case]])
