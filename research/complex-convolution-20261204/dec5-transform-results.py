"""Summarize matched full-process observations, keeping both orders separate."""
from collections import defaultdict
from statistics import median
from measure import here
from judge import checked, save

names = ["even-quotient-screen", "even-quotient-reverse", "regular-even-screen", "regular-even-reverse",
         "single-gaussian-screen", "single-gaussian-reverse", "linear-gaussian-zen-screen", "linear-gaussian-zen-reverse",
         "unwrapped-zen-first", "unwrapped-zen-reverse", "half-embedding-screen", "half-embedding-reverse",
         "half-embedding-zen-first", "half-embedding-zen-reverse",
         "gaussian-pairs-screen", "gaussian-pairs-reverse", "reader-lifetime-first", "reader-lifetime-reverse",
         "half-weight-screen", "half-weight-reverse"]
out = {}
for name in names:
    meta, rows = checked(name)
    variants = list(meta["binaries"])
    groups = defaultdict(dict)
    for r in rows:
        key = (r["case"],r["variant"])
        assert r["rep"] not in groups[key]
        groups[key][r["rep"]] = r
    cases = sorted({r["case"] for r in rows})
    count = max(r["rep"] for r in rows) + 1
    assert len(rows) == len(cases)*len(variants)*count
    by_case = {}
    for case in cases:
        reference = groups[case, variants[0]]
        columns = {}
        for v in variants:
            measurements = groups[case, v]
            assert set(measurements) == set(reference) == set(range(count))
            assert all(measurements[i]["seed"] == reference[i]["seed"] for i in reference)
            columns[v] = dict(
                wall_ms = median(r["wall_ms"] for r in measurements.values()),
                gain_ms = median(reference[i]["wall_ms"]-r["wall_ms"] for i,r in measurements.items()),
                user_ms = median(r["user_ms"] for r in measurements.values()),
                sys_ms = median(r["sys_ms"] for r in measurements.values()),
                rss_mib = median(r["rss_kib"]/1024 for r in measurements.values()))
        by_case[case] = columns
    out[name] = dict(samples=len(rows), meta=meta, cases=by_case)
save(here/"dec5-transform-results.json",out)
