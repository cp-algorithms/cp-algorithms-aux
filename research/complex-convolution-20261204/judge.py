"""Post a selected, verified release once and collect the public result."""
import argparse
from datetime import datetime, timezone
import fcntl
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import sys

from measure import here, work

sys.path.insert(0,str(work.parent/"lc-reclaim-20261202/judge"))
import judge_io


def save(path, item):
    if path.exists():
        assert json.loads(path.read_bytes())==item, path
    else:
        with path.open("x") as f:
            json.dump(item,f,indent=2)
            f.write("\n")


def checked(name):
    with (here/(name+".jsonl")).open() as f:
        meta=json.loads(next(f))["meta"]
        return meta,[json.loads(line) for line in f]


def validate_large():
    digest="0fbc8648fba114cbe26bc75d152eaadb85582e671c772a18cd0892a7e74578a1"
    name="gaussian-interval"
    expected=json.loads((here/"opening.json").read_bytes())["problems"]["convolution_mod_large"]["adamant"]["cases"].keys()
    for check in ("large-interval-official","large-interval-gcc152","large-interval-gcc152-v3"):
        meta,rows=checked(check)
        assert meta["sources"][name]==digest and len(rows)==54 and {r["case"] for r in rows}==expected
        assert all(r["variant"]==name and r["output"] for r in rows)
    for file,count in [("gaussian-interval-independent",37),("interval-check",72)]:
        j=json.loads((here/(file+".json")).read_bytes())
        assert j["source"]==digest and len(j["cases"])==count
    meta,rows=checked("large-interval-confirm")
    cases={r["case"] for r in rows}
    assert meta["sources"][name]==digest and len(cases)==16 and len(rows)==128
    def measured(c,v):return median(r["wall_ms"] for r in rows if r["case"]==c and r["variant"]==v)
    assert all(measured(c,name)<measured(c,"405219") for c in cases)
    return "convolution_mod_large",name,digest,54


def validate_regular():
    problem="convolution_mod"
    name="regular-direct"
    digest="0f3fa82860b6e306697b49943a344426c9ba3259bda1a2fa4893442f83267a82"
    expected=json.loads((here/"opening.json").read_bytes())["problems"][problem]["adamant"]["cases"].keys()
    for check in ("regular-direct-all","regular-direct-gcc152","regular-direct-gcc152-v3"):
        meta,rows=checked(check)
        assert meta["sources"][name]==digest and len(rows)==53 and {r["case"] for r in rows}==expected
        assert all(r["variant"]==name and r["output"] for r in rows)
    for file,count in [("regular-direct-independent",37),("regular-coordinates",10)]:
        report=json.loads((here/(file+".json")).read_bytes())
        assert report["source"]==digest and len(report["cases"])==count
    assert sum(r["coordinates"] for r in report["cases"])==20971520
    trials=json.loads((here/"milan-summary.json").read_bytes())["regular"]
    builds=json.loads((work/"gcc152/regular-builds.json").read_bytes())["records"]
    assert any(r["program"]==name and r["arch"]=="znver3" and r["source"]==digest for r in builds)
    assert all(v["faster"]==v["cases"]==17 and v["median_saved_ms"]>0 for v in trials.values())
    return problem,name,digest,53


def validate_bounded(tag):
    if tag=="billion-bounded":
        problem,name,digest,count,base="convolution_mod_1000000007",tag,"66960112c3d761f4fdb9b7a5da4cd9261f317a04d2229cea9069f89fd19289ac",48,"421601"
    else:
        assert tag=="regular-bounded-packed"
        problem,name,digest,count,base="convolution_mod",tag,"804670cfdcc9b7e9eb816efc4f46ac551bfe41157de2481943fa7b8a891f467d",53,"421260"
    expected=json.loads((here/"opening.json").read_bytes())["problems"][problem]["adamant"]["cases"].keys()
    for arch in ["znver3","x86-64-v3"]:
        meta,rows=checked(name+"-official-"+arch)
        cost=json.loads((work/"gcc152"/(name+"-"+arch+"-cost.json")).read_bytes())
        assert meta["sources"][name]==cost["source"]==digest and meta["binaries"][name]==cost["binary"]
        assert cost["returncode"]==0 and cost["wall_s"]<30 and cost["rss_kib"]<1024**2
        assert len(rows)==count and {r["case"] for r in rows}==expected and all(r["output"] for r in rows)
    independent=json.loads((here/(name+"-independent.json")).read_bytes())
    assert independent["source"]==digest and len(independent["cases"])==37
    exact=json.loads((here/(name+"-coordinates.json")).read_bytes())
    assert exact["source"]==digest and sum(c["coordinates"] for c in exact["cases"])==(20971520 if count==48 else 10485760)
    assert all(max(c["max_error"])<0.5 for c in exact["cases"])
    short=name.split("-")[0]
    if count==53:
        _,= [r for r in json.loads((here/"shear-bounds.json").read_bytes()) if r["source"]==digest and r["sampled"]==2**21 and max(r["bounds"])<32768]
    meta,rows=checked("bounded-"+short+"-maxima")
    assert meta["sources"][name]==digest
    cases={r["case"] for r in rows}
    assert len(cases)==17
    samples={(r["case"],r["variant"],r["rep"]):r["wall_ms"] for r in rows}
    for case in cases:
        assert median(samples[case,base,i]-samples[case,name,i] for i in range(8))>0
    return problem,name,digest,count


def validate_cubic():
    name="billion-cubic-split-verified-batched"
    digest="5a4601cfa209b6f22e7ac19b32415594de15103a437dd767a1398253cef926f1"
    problem="convolution_mod_1000000007"
    expected=set(json.loads((here/"opening.json").read_bytes())["problems"][problem]["adamant"]["cases"])
    assert len(expected)==48
    for arch in ("znver3","x86-64-v3"):
        meta,rows=checked("cubic-batched-official-"+arch)
        compiled=json.loads((work/"gcc152"/(name+"-"+arch+"-cost.json")).read_bytes())
        timed=compiled if arch!="znver3" else json.loads((work/"gcc152"/(name+"-"+arch+"-repeat-cost.json")).read_bytes())
        assert meta["sources"][name]==compiled["source"]==timed["source"]==digest
        assert meta["binaries"][name]==compiled["binary"]==timed["binary"]
        assert timed["returncode"]==0 and timed["wall_s"]<30 and timed["rss_kib"]<1024**2
        assert len(rows)==48 and {r["case"] for r in rows}==expected and all(r["output"] for r in rows)
    separate=json.loads((here/(name+"-independent.json")).read_bytes())
    assert separate["source"]==digest and len(separate["cases"])==37
    stress=json.loads((here/"cubic-batched-stress.json").read_bytes())
    assert stress["sources"][name+"-znver3"]==digest and len(stress["cases"])==6
    assert all(r["checked_wrong"]==r["entropy_failure_wrong"]==0 for r in stress["cases"])
    totals=json.loads((here/"cubic-milan-summary.json").read_bytes())
    builds=json.loads((here/"cubic-milan-resolved-staging.json").read_bytes())["build"]
    assert any(b.get("source")==digest and b.get("binary")==separate["exe"] for b in builds)
    assert totals["samples"]==816 and all(r["421601"]["faster_general"]==9 for r in totals["comparisons"].values())
    def io_block(path):
        data=path.read_bytes()
        a=data.index(b"// lib/io/fixed32.hpp");end=b"}  // namespace fields11"
        return data[a:data.index(end,a)+len(end)]
    assert io_block(work/(name+".cpp"))==io_block(here/"billion-bounded.cpp")
    return problem,name,digest,48


def validate_packed_cubic():
    name = "billion-packed-cubic"
    digest = "01e5f1a1992307654ce16ffbcfe307b6b01bf1d1752aaba3d069b53abdbb4644"
    problem = "convolution_mod_1000000007"
    expected = set(json.loads((here / "opening.json").read_bytes())["problems"][problem]["adamant"]["cases"])
    assert len(expected) == 48
    independent = json.loads((here / (name + "-independent.json")).read_bytes())
    assert independent["source"] == digest and len(independent["cases"]) == 37
    for arch, suffix in [("znver3", "zen"), ("x86-64-v3", "v3")]:
        meta, run = checked("packed-cubic-official-" + suffix)
        rows = [r for r in run if r["variant"] == name]
        cost = json.loads((work / "gcc152" / (name + "-" + arch + "-cost.json")).read_bytes())
        assert cost["source"] == meta["sources"][name] == digest
        assert meta["binaries"][name] == cost["binary"]
        assert cost["returncode"] == 0 and cost["wall_s"] < 30 and cost["rss_kib"] < 1024**2
        assert len(rows) == 48 and {r["case"] for r in rows} == expected and all(r["output"] for r in rows)
        if arch == "znver3":
            assert independent["exe"] == cost["binary"]
    boundaries = json.loads((here / (name + "-unequal-boundaries.json")).read_bytes())
    assert boundaries["source"] == digest and len(boundaries["cases"]) == 11
    assert sum(r["coefficients"] for r in boundaries["cases"]) == 2137978
    stress = json.loads((here / "packed-cubic-stress.json").read_bytes())
    assert stress["sources"][name + "-znver3"] == digest and stress["binaries"][name + "-znver3"] == independent["exe"]
    assert len(stress["cases"]) == 6 and all(r["checked_wrong"] == r["entropy_failure_wrong"] == 0 for r in stress["cases"])
    stage = json.loads((here / "packed-cubic-milan-staging.json").read_bytes())
    assert any(b["source"] == digest and b["binary"] == independent["exe"] for b in stage["build"])
    timing = json.loads((here / "packed-cubic-milan-summary.json").read_bytes())
    assert timing["samples"] == 2304 and set(timing["comparisons"]) == {"first", "reverse"}
    for pair in timing["comparisons"].values():
        assert pair["421601"]["faster_general"] == 9 and set(pair["421601"]["by_case"]) == expected
    for path in [work / (name + ".cpp"), here / "billion-cubic-split-verified-batched.cpp"]:
        data = path.read_bytes()
        start = data.index(b"// lib/io/fixed32.hpp")
        end_marker = b"}  // namespace fields11"
        block = data[start:data.index(end_marker,start) + len(end_marker)]
        assert sha256(block).hexdigest() == "fbba76d297fd042205391b72202571b53d3a5dcb138bb6dd1cf82ba0ef16ae00"
    return problem, name, digest, 48

def validate_large_centered():
    name="large-centered-short"
    digest="0ffff68da41fb84ab8d243743fb6baf617826cefe0b90d40d7db5cae1c0ab78d"
    problem="convolution_mod_large"
    previous="gaussian-interval"
    expected=set(json.loads((here/"judge"/previous/"result.json").read_bytes())["cases"])
    assert len(expected)==54
    builds={}
    for arch,suffix in [("znver3","zen"),("x86-64-v3","v3")]:
        meta,rows=checked(name+"-official-"+suffix)
        cost=json.loads((work/"gcc152"/(name+"-"+arch+"-cost.json")).read_bytes())
        assert cost["source"]==meta["sources"][name]==digest
        assert cost["binary"]==meta["binaries"][name] and cost["returncode"]==0
        assert cost["wall_s"]<30 and cost["rss_kib"]<1024**2
        assert len(rows)==54 and {r["case"] for r in rows}==expected and all(r["output"] for r in rows)
        builds[arch]=cost["binary"]
    independent=json.loads((here/(name+"-independent.json")).read_bytes())
    boundary=json.loads((here/(name+"-boundary.json")).read_bytes())
    assert independent["source"]==boundary["source"]==digest
    assert independent["exe"]==boundary["binary"]==builds["znver3"]
    assert len(independent["cases"])==37 and len(boundary["cases"])==9
    assert sum(r["n"]+r["m"]-1 for r in boundary["cases"])==9462516
    stress=json.loads((here/(name+"-stress.json")).read_bytes())
    assert stress["source"]==digest
    real={f"fft_killer_{i:02d}" for i in [2,4,6,8]}
    short={f"small_and_large_{i:02d}" for i in range(4)}
    broad={"max_random_00","max_random_01","max_ans_zero_00"}
    for c in ("alternating","impulses"):
        runs=[v for v in stress["runs"] if v["case"]==c]
        assert len(runs)==4 and len({r["output"] for r in runs})==1
        assert {r["trace"] for r in runs if r["mode"]=="normal"}=={"","rejected" if c=="alternating" else "accepted"}
        assert any(r["mode"]=="normal" and r["binary"]==builds["znver3"] for r in runs)
        assert any(r["mode"]=="fault" and r["trace"]=="rejected" for r in runs)
        assert any(r["mode"]=="no entropy" and r["trace"]=="no entropy" for r in runs)
    assert {r["case"] for r in stress["runs"] if r["trace"]=="accepted" and r["case"] in real}==real
    for order in ["first","reverse"]:
        meta,rows=checked(name+"-zen-"+order)
        assert meta["sources"][name]==digest and meta["binaries"][name]==builds["znver3"]
        assert {r["case"] for r in rows}==real|short|broad
        samples={(r["case"],r["variant"],r["rep"]):r["wall_ms"] for r in rows}
        assert len(samples)==len(rows)==11*2*4
        def gain(c):return median(samples[c,previous,i]-samples[c,name,i] for i in range(4))
        for group in (real,short):
            assert median(gain(c) for c in group)>50 and sum(gain(c)>0 for c in group)>=3
    for src in [here/(previous+".cpp"),work/(name+".cpp")]:
        raw=src.read_bytes();a=raw.index(b"// lib/io/fixed32.hpp");end=b"}  // namespace fields10"
        assert sha256(raw[a:raw.index(end,a)+len(end)]).hexdigest()=="ccd582be422abcdb9a3c0948411272db996e925a755f76459bbfb67ccfa8f6df"
    return problem,name,digest,len(expected)

def report(path):
    return json.loads((here / (path + ".json")).read_bytes())


def check_release_builds(name, digest, prefix, cases, independent):
    assert independent["source"] == digest and len(independent["cases"]) == 37
    for arch, suffix in [("znver3", "zen"), ("x86-64-v3", "v3")]:
        meta, run = checked(prefix + "-official-" + suffix)
        rows = [r for r in run if r["variant"] == name]
        cost = json.loads((work / "gcc152" / (name + "-" + arch + "-cost.json")).read_bytes())
        assert meta["sources"][name] == cost["source"] == digest
        assert meta["binaries"][name] == cost["binary"] and cost["returncode"] == 0
        assert cost["wall_s"] < 30 and cost["rss_kib"] < 1024**2
        assert len(rows) == len(cases) and {r["case"] for r in rows} == cases and all(r["output"] for r in rows)
        if arch == "znver3":
            assert cost["binary"] == independent["exe"]


def validate_low_words():
    name = "billion-low-words"
    digest = "7b4618e494daa068567ee599f053e434381bcd6c5e18283bcce5f45061f6040a"
    previous = report("judge/billion-packed-cubic/result")
    expected = set(previous["cases"])
    assert previous["id"] == 421655 and len(expected) == 48
    independent = report(name + "-independent")
    check_release_builds(name, digest, "low-words", expected, independent)
    stress = report(name + "-stress")
    assert stress["sources"][name + "-znver3"] == digest
    assert stress["binaries"][name + "-znver3"] == independent["exe"]
    assert len(stress["cases"]) == 6 and all(r["checked_wrong"] == r["entropy_failure_wrong"] == 0 for r in stress["cases"])
    coordinates = report("low-words-coordinates")
    assert coordinates["source"] == digest and coordinates["lifts"] == 2**21
    stage = report("low-words-milan-staging")
    assert any(b["source"] == digest and b["binary"] == independent["exe"] for b in stage["build"])
    timing = report("low-words-milan-summary")
    assert timing["samples"] == 816 and set(timing["comparisons"]) == {"first", "reverse"}
    for order in timing["comparisons"].values():
        gain = order[name]
        assert gain["general_median"] > 0 and len(gain["by_case"]) == 17
        for case, baseline in previous["cases"].items():
            if baseline["ms"] == previous["ms"]:
                assert gain["by_case"][case] > 0
    data = (work / (name + ".cpp")).read_bytes()
    start = data.index(b"// lib/io/fixed32.hpp")
    end = b"}  // namespace fields11"
    assert sha256(data[start:data.index(end, start) + len(end)]).hexdigest() == "fbba76d297fd042205391b72202571b53d3a5dcb138bb6dd1cf82ba0ef16ae00"
    return "convolution_mod_1000000007", name, digest, len(expected)


def validate_short_words():
    name = "regular-short-words-8192"
    digest = "5c48c1de8b6b454c67999e0e5abb9c8949040a7fa9174b6134f1c7c16fe712f5"
    baseline = "regular-bounded-packed"
    previous = report("judge/" + baseline + "/result")
    cases = set(previous["cases"])
    assert previous["id"] == 421627 and len(cases) == 53
    independent = report("regular-short-words-gcc152-independent")
    check_release_builds(name, digest, "short-words", cases, independent)
    boundary = report("regular-short-words-gcc152-boundary")
    assert boundary["source"] == digest and boundary["binary"] == independent["exe"]
    assert len(boundary["cases"]) == 9 and sum(r["n"]+r["m"]-1 for r in boundary["cases"]) == 1212576
    short = {c for c in cases if c.startswith("small_and_large_")}
    assert len(short) == 4
    for order in ("first", "reverse"):
        meta, rows = checked("short-words-zen-" + order)
        assert meta["sources"][name] == digest and meta["binaries"][name] == independent["exe"]
        samples = {(r["case"],r["variant"],r["rep"]):r["wall_ms"] for r in rows}
        assert len(samples) == len(rows) == 13*3*8
        for c in short:
            for other in (baseline,"409465"):
                assert median(samples[c,other,i]-samples[c,name,i] for i in range(8)) > 0
    data = (work / (name + ".cpp")).read_bytes()
    kernel = (here / "short-gaussian.hpp").read_bytes()
    assert data.count(kernel) == 1 and (here / "large-centered-short.cpp").read_bytes().count(kernel) == 1
    def io(path):
        data = path.read_bytes()
        start = data.index(b"// lib/io/fixed32.hpp")
        end = b"}  // namespace fields10"
        return data[start:data.index(end,start)+len(end)]
    assert io(work / (name + ".cpp")) == io(here / (baseline + ".cpp"))
    return "convolution_mod", name, digest, len(cases)


def validate_unwrapped():
    name = "large-unwrapped-release-input"
    digest = "202c47ecdcf345f4e6011d108835a8a20b1ee35197890c9175020da78d68fff9"
    previous = "large-centered-short"
    cases = set(report("judge/" + previous + "/result")["cases"])
    assert len(cases) == 54
    independent = report(name + "-independent")
    check_release_builds(name, digest, "unwrapped-release", cases, independent)
    boundaries = report(name + "-boundaries")
    assert boundaries["source"] == digest and boundaries["binary"] == independent["exe"]
    assert len(boundaries["cases"]) == 9
    assert sum(row["n"] + row["m"] - 1 for row in boundaries["cases"]) == 117440605
    for order in ("first", "reverse"):
        meta, rows = checked("reader-lifetime-" + order)
        assert meta["sources"][name] == digest and meta["binaries"][name] == independent["exe"]
        assert len(rows) == 48
        for case in ("random_00", "random_01"):
            samples = {(r["variant"], r["rep"]): r["wall_ms"] for r in rows if r["case"] == case}
            for control in (previous, "large-release-input"):
                assert median(samples[control, i] - samples[name, i] for i in range(4)) > 20
        rss = {(r["case"], r["variant"]):r["rss_kib"] for r in rows if r["rep"] == 0}
        assert rss["max_random_01", previous] - rss["max_random_01", name] > 256*1024
    def io(path):
        text = path.read_bytes()
        left, last = text.index(b"// lib/io/fixed32.hpp"), b"}  // namespace fields10"
        return text[left:text.index(last, left) + len(last)]
    assert io(work / (name + ".cpp")) == io(here / (previous + ".cpp"))
    return "convolution_mod_large", name, digest, len(cases)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("tag",choices=["large","regular","billion-bounded","regular-bounded-packed","billion-cubic","packed-cubic","large-centered","low-words","short-words","large-unwrapped-release"])
    parser.add_argument("action",choices=["submit","watch","result"])
    args=parser.parse_args()
    if args.tag in ("large","regular"):
        problem,name,digest,count=validate_large() if args.tag=="large" else validate_regular()
    elif args.tag=="billion-cubic": problem,name,digest,count=validate_cubic()
    elif args.tag=="packed-cubic": problem,name,digest,count=validate_packed_cubic()
    elif args.tag=="large-centered": problem,name,digest,count=validate_large_centered()
    elif args.tag=="low-words": problem,name,digest,count=validate_low_words()
    elif args.tag=="short-words": problem,name,digest,count=validate_short_words()
    elif args.tag=="large-unwrapped-release": problem,name,digest,count=validate_unwrapped()
    else: problem,name,digest,count=validate_bounded(args.tag)
    source=work/(name+".cpp")
    raw=source.read_bytes()
    assert sha256(raw).hexdigest()==digest
    dest=here/(name+".cpp")
    if dest.exists(): assert dest.read_bytes()==raw
    else:
        with dest.open("xb") as f: f.write(raw)
    out=here/"judge"/name
    out.mkdir(parents=True,exist_ok=True)
    judge_io.root=out
    judge_io.old=here
    judge_io.problems={problem:(dest.name,digest,count)}
    import submit_checked
    receipt=out/(problem+"-receipt.json")
    if args.action=="submit":
        with (work/"publication.lock").open("a") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
            if receipt.exists():
                print("Already submitted",json.loads(receipt.read_bytes())["id"])
                return
            queue=judge_io.get("/monitoring")["task_queue"]
            if queue["pending_tasks"] or queue["running_tasks"]:
                print("Deferred before posting; judge queue",queue,flush=True)
                return
            recent=judge_io.get("/submissions",user="adamant",order="-id",limit=20)["submissions"]
            terminal={"AC","WA","TLE","RE","MLE","OLE","CE","IE","PE","FAIL","UNKNOWN"}
            if any(row["status"] not in terminal for row in recent):
                print("Deferred before posting; an account submission is still running",flush=True)
                return
            page=judge_io.get("/submissions",user="adamant",problem=problem,order="-id",limit=1000)
            entries=page["submissions"]
            assert page["count"]==len({r["id"] for r in entries})==len(entries)
            assert all(r["user_name"]=="adamant" and r["problem_name"]==problem for r in entries)
            matches=[]
            for row in entries:
                if row["id"]<=421601:break
                details=judge_io.get("/submissions/"+str(row["id"]))
                if sha256(details["source"].encode()).hexdigest()==digest:matches.append(row["id"])
            assert len(matches)<=1
            if matches:
                save(receipt,dict(id=matches[0],problem=problem,sha256=digest))
                print("Reconciled existing submission",matches[0],flush=True)
                return
            before=out/"before.json"
            if not before.exists():
                save(before,dict(utc=datetime.now(timezone.utc).isoformat(),queue=queue,account_entries=len(entries),
                                 last_id=entries[0]["id"],source=digest,authorization="December 4 standing permission for occasional submissions"))
            submit_checked.submit()
    elif args.action=="watch":
        if (out/"verdicts.json").exists():
            print(json.loads((out/"verdicts.json").read_bytes()))
        else: submit_checked.watch()
    else:
        sid=json.loads(receipt.read_bytes())["id"]
        d=submit_checked.verify_detail(problem,sid)
        assert d["overview"]["status"] in {"AC","WA","TLE","RE","MLE","OLE","CE","IE","PE","FAIL","UNKNOWN"}
        opening=json.loads((here/"opening.json").read_bytes())["problems"][problem]
        cases={c["case"]:dict(status=c["status"],ms=round(c.get("time",0)*1000),
                             baseline_ms=opening["adamant"]["cases"][c["case"]],lc_opt_ms=opening["Aiyiyi"]["cases"][c["case"]])
               for c in d["case_results"]}
        if d["overview"]["status"]=="AC":
            assert len(cases)==count and all(c["status"]=="AC" for c in cases.values())
        result=dict(id=sid,status=d["overview"]["status"],ms=round(d["overview"]["time"]*1000),tests_current=d["overview"]["is_latest"],
                    memory=d["overview"]["memory"],source=digest,cases=cases)
        save(out/"result.json",result)
        print(sid,result["status"],result["ms"],"ms,",len(cases),"cases; largest",sorted(cases,key=lambda k:-cases[k]["ms"])[:3])


if __name__=="__main__":
    main()
