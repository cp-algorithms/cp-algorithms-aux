from statistics import median
import subprocess
from judge import checked, save
from measure import hash_file, here, work

probe = work/"large-root-values-probe"
entries, different, signs, error = subprocess.check_output([probe],text=True).split()
assert (int(entries),int(different),int(signs),float(error)) == (1747625,0,0,0)
orders = {}
for name in ("large-roots-first","large-roots-reverse","large-profile-calibration"):
    meta, rows = checked(name)
    names = list(meta["binaries"])
    baseline = names[0]
    cases = sorted({r["case"] for r in rows})
    assert len(rows)==len(cases)*len(names)*4
    scores = {}
    for c in cases:
        costs = {(r["variant"],r["rep"]):r for r in rows if r["case"]==c}
        assert len(costs)==len(names)*4
        scores[c] = {}
        for v in names:
            scores[c][v] = dict(
                saved_ms=median(costs[baseline,i]["wall_ms"]-costs[v,i]["wall_ms"] for i in range(4)),
                wall_ms=median(costs[v,i]["wall_ms"] for i in range(4)),
                sys_ms=median(costs[v,i]["sys_ms"] for i in range(4)),
                rss_kib=median(costs[v,i]["rss_kib"] for i in range(4)))
    orders[name]=dict(comparisons=scores,samples=len(rows),meta=meta)
save(here/"large-root-values-results.json",dict(probe_source=hash_file(probe.with_suffix(".cpp")),probe_binary=hash_file(probe),
     constants=int(entries),different=int(different),signed_zero_changes=int(signs),max_difference=float(error),runs=orders))
