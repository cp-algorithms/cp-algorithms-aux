# Claude continuation (from 5 Dec 2026, 21:40 CET)

Codex chat `01a23486` ran out of usage on 5 Dec at 18:19 CET. This file continues [HANDOFF.md](HANDOFF.md) and [README.md](README.md). The Claude session is "Find Library Checker opportunities" in `cp-algorithms-aux`.

## Rules in force

- Judge submissions need no further approval if infrequent: one at a time, empty queue (okulkov, 4 Dec).
- Timings only on Euler (EPYC 7763). The laptop is for compiling and correctness.
- Nothing else public without approval. No commits: the research folder is untracked.

## Standings rechecked on the judge API, 5 Dec 20:45 UTC

| Problem | Ours | lc-opt |
|---|---:|---:|
| 1,000,000,007 | 20 ms (421796) | 22 ms (409640) |
| 998244353 | 21 ms (421627) | 12 ms (409465) |
| Large | 701 ms (421657, 421615) | 418 ms (409657) |

## Where Codex's last screens ended

Radix-four formula for short transforms (`short-centered-butterfly.py`), block certificate widths, companion Horner, Large float digits: all within noise in its local screens. The single cubic-field certificate costs 0.43 ms against 0.53 ms for the four-point check in the isolated clock (`cubic-certificate-times.json`).

## New direction: kernel-side work

`strace` of the 20 ms binary on Euler: all buffers are huge-page aligned, the output is 41 `write` calls of 256 kB (about 3.5 ms in the kernel), and one 4 MiB spectrum is unmapped and a fresh 4 MiB answer mapped right after (two more huge-page faults). Codex's tuning was all user-side arithmetic.

Candidates (generators `stacked-candidate.py`, `kernel-side.py`, `large-park-right.py`):

- `billion-stacked-half-certificate`: composed half-block embeddings + single cubic-field certificate.
- `billion-stacked-reuse`: the same, answer words stored in the consumed right spectrum (no unmap/map, 4 MiB less fresh memory).
- `billion-stacked-reuse-populate`: the same + `MAP_POPULATE` on the input mapping.
- `billion-low-words-reuse`: only the buffer reuse on the 20 ms source.
- `large-park-right`: at full size the first branch is parked in the right operand's words after its second lift, and the upper half of the answer is printed from there. The upper 64 MiB of `a` is never touched.

Tools: `euler-stage.py NAME launch|collect` and `euler-run.py` run N interleaved rounds per case on one EPYC 7763 core with binaries and libraries copied to `/dev/shm`, and hash every output. `kernel-side-stress.py` runs the six adversarial products with and without verification entropy.

## Log

See the sections below; newest last.

### 5 Dec, 22:50 CET: first Euler comparison (job 23758708, eu-a2p-518, 3,060 hashed runs)

Summary in `kernel-side-euler-summary.json`, samples in `kernel-side-euler-23758708.json.gz`. 30 interleaved rounds per case, baseline `billion-low-words` (421796, about 27.6 ms wall on that node).

`billion-stacked-reuse` saved time on all nine dense cubic-path cases: paired medians +0.32 to +1.21 ms, including `fft_killer_07` +0.73 (25/30 rounds faster), `max_ans_zero_00` +0.70 (22/30), `max_random_00` +0.56, `max_random_01` +0.67. The centered-path cases (`all_same_*`, `fft_killer_02/04/06/08`) do not use the changed code and scatter around zero. `MAP_POPULATE` adds nothing measurable. Reuse alone on the 20 ms source: +0.70 and +0.39 on the two limiting cases.

Correctness of `billion-stacked-reuse` and `-populate` (GCC 15.2, znver3): 48/48 official cases byte-identical to 421796 (`kernel-side-official-zen.jsonl`), 37 independent products each, and for `-populate` six adversarial products with and without verification entropy (`billion-stacked-reuse-populate-stress.json`; four have wrong raw answers and are recovered).

**Not submitted.** Next step: run `kernel-side-stress.py billion-stacked-reuse`, build x86-64-v3 and pass 48/48, review the diff against `billion-low-words.cpp`, then submit `billion-stacked-reuse` once on an empty queue (`.verify-helper/cache/lc-fft-20261204/billion-stacked-reuse.cpp`, SHA-256 `79e2697b…`).

### Large: `large-park-right` (not yet verified)

GCC 15.2 znver3 builds exist for `large-park-right`, `large-park-right-populate`, `large-populate`. The 54-case official check was started at 22:45 CET into `park-right-official-zen.jsonl`; read it before trusting anything. No timing yet: Euler needs the Large inputs (check older `lc-fft-*` scratch directories) and `euler-stage.py` needs a `large` entry in `REFERENCE`. Expected saving is the first touch of 64 MiB, a few ms of 701.

### 998244353

`regular-bounded-packed` (421627) allocates 4+2+4+4 MiB with no re-allocation, so the buffer trick has nothing to remove. The gap to lc-opt (21 vs 12 ms) is transform arithmetic. No candidate.

No SSH failure occurred. No Euler job is pending.

### 5 Dec, 23:05 CET: Large official check finished

`large-park-right` and `large-park-right-populate` (GCC 15.2, znver3) pass 54/54 official cases through the official checker, with output bytes identical to `large-centered-short` (421657) on every case (`park-right-official-zen.jsonl`, 162 rows). Still open for Large: independent products, x86-64-v3 build, and an Euler timing.

### 5 Dec, about 22:30 CET: two 1e9+7 submissions, headline still 20 ms

- **421830** (`billion-stacked-reuse-release`, SHA-256 `c86caf41…`): AC, 26 ms. The two cases that set 20 ms in 421796 (`fft_killer_07`, `max_ans_zero_00`) took 18 ms. The 26 ms came from `fft_killer_06` (16 → 26) and `medium_02` (1 → 12), both on unchanged code: judge outliers. `random_01` took 20 on the old unequal-size path. Per-case table: `stacked-reuse-judge.json`. Before posting: stress products on this variant passed, x86-64-v3 build passed 48/48, and the release differs from the tested build only by a header comment (identical `.text`, `.rodata`, `.data`).
- **`billion-stacked-reuse-padded`** (`padded-cubic.py`): unequal operands of a 2^20-point product are zero-padded to 2^19 words and take the cubic path. Euler job 23759670 (eu-a2p-532, 30 rounds, 19 cases incl. `random_00/01` sent as extras): `random_00` +2.26 ms, `random_01` +2.14 ms (29/30 rounds each) against 421796; dense cases +0.5 to +0.9 ms as before. Checks: 48/48 on znver3 and x86-64-v3, 37 independent products, nine unequal boundary shapes with and without entropy (`…-padded-boundaries.json`), six stress products.
- **421834** (padded, SHA-256 `6addbf4c…`): AC, **20 ms**. 22 cases faster, 15 tied, 11 slower than 421796. Every case is at 19 ms or below except `max_random_00` at 20 (it was 19 in 421796 and 421830). `random_00/01` 19 → 18, `fft_killer_07` 20 → 17, `max_ans_zero_00` 20 → 19. Table: `padded-judge.json`.

So the full-size random product sits on the 19/20 boundary. Another 0.5 ms on that case is needed for a reliable 19. A `perf` profile of the padded binary on Euler was started to find it (script in the session scratchpad, output in the `lc-fft-kernel-20261205-e3f701f3d2e9` scratch directory as `perf-<job>.log`).

Large inputs are not on Euler (no `in/large` under any `lc-fft-*` scratch directory), so timing `large-park-right` needs an upload of about 320 MB per case.

### 5 Dec, late evening: Large `large-park-right`, timed, not submitted

Euler job 23760373 (eu-a2p-528, 12 rounds, three full-size inputs uploaded with the packet, 144 hashed runs; `large-park-euler-summary.json`). Against 421657's source (about 870–880 ms wall there): `large-park-right` paired medians +8.2, +2.1, +10.0 ms on `max_random_00`, `max_random_01`, `max_ans_zero_00`, but only 7/12 rounds faster on each, so the evidence is weak. `MAP_POPULATE` variants were neutral or slower; drop them. Checks for `large-park-right` (SHA-256 `9ce9ad81…`): 54/54 official cases on znver3 and x86-64-v3 with bytes identical to 421657 (`park-right-official-zen.jsonl`, `park-right-official-v3.jsonl`). The parked path only exists at n = m = 2^24, which the official maximum cases cover; no smaller independent product reaches it.

The submit command `python3 judge-claude.py convolution_mod_large large-park-right 54 submit` was refused by the session's permission classifier on 5 Dec, so the decision was put to okulkov.

### 5 Dec, late evening: radix-four butterflies on the padded release

`padded-centered-butterfly.py` applies Codex's `short-centered-butterfly.py` to `billion-stacked-reuse-padded`. Both modes pass 48/48 (znver3, `padded-butterfly-official-zen.jsonl`). Euler job 23760619 times them on the four key cases, 40 rounds; collect with `python3 euler-stage.py padded-butterfly collect`.

### Profile of the padded release (Euler, user time only, `max_random_00`)

Transforms about 39%, pointwise products 12.5%, cubic lift and interpolation 19.4%, input parsing 8.8%, output formatting 5.3%, certificate 5.2%. Random inputs contain about 10% tokens shorter than nine digits, so the fixed-width reader stops within the first block and the general parser reads the rest; `fft_killer_*` inputs are all nine digits. This accounts for the roughly 0.7 ms by which `max_random_*` trails `fft_killer_*`. A hybrid reader was estimated at 0.25 ms at best and not built.

### 5 Dec, late evening: butterflies positive, combined candidate prepared; Large posted

- Euler job 23760619 (eu-a2p-513, 40 rounds, four key cases, baseline padded release): `billion-padded-centered-butterfly-1` +0.37 (31/40), +0.30 (23/40), +0.47 (31/40) ms on `max_ans_zero_00`, `max_random_00`, `max_random_01`, and −0.02 on `fft_killer_07`. Mode 2 is weaker. Summary `padded-butterfly-euler-summary.json`.
- `padded-narrow.py` tracks the largest output word during interpolation so the writer skips its width scan. `narrow-wide-check.py` forces ten-digit outputs on full-size and padded shapes.
- Combined candidate `billion-narrow-padded-centered-butterfly-1` (SHA-256 `580e3f4a…`): 48/48 on znver3 and x86-64-v3 (`final-official-zen.jsonl`, `final-official-v3.jsonl`), 37 independent products, nine boundary shapes, five ten-digit checks, six stress products. Euler job 23761255 (`padded-final`) compares it with the padded release; if it holds its gain on `max_random_00`, submit it once with `python3 judge-claude.py convolution_mod_1000000007 billion-narrow-padded-centered-butterfly-1 48 submit`.
- Large: okulkov answered "Submit it (Recommended)" to the prompt for `large-park-right` on 5 Dec. Posted once as **421837**. Collect with `python3 judge-claude.py convolution_mod_large large-park-right 54 watch`.

### 998244353 against lc-opt (judge case times, 421627 vs 409465)

All dense cases take 20–21 ms against 11–12 ms. The short-by-long cases of 421803 are already at 7 ms against 7–9. The 1e9+7 cubic path now runs the same-size product in 18–19 ms, so porting it to 998244353 could gain 1–2 ms at most, and Codex found the cubic's raw answers misround on that prime (34 outputs over five inputs), which forces the fallback. No route to 12 ms with double-precision transforms is in sight; the difference is transform arithmetic (about 12 ms against 3.5 ms in Codex's matched profile).

### 5 Dec, late evening: Large 421837 accepted at 700 ms; final 1e9+7 timing

- **421837** (`large-park-right`): AC 54/54, **700 ms** (previous best 701). `max_random_00` 701 → 695, `max_random_01` 700 → 697, `max_ans_zero_00` 697 → 698. The headline case was `fft_killer_01` at 700 (683 in 421657), which does not use the changed path. Thirteen other heavy cases: median change 0. Table `park-right-judge.json`. The gain is a few ms on the two random maxima and within the judge's run-to-run noise overall.
- Euler job 23761255 (eu-a2p-534, 40 rounds, key cases, baseline padded release 421834): combined candidate `billion-narrow-padded-centered-butterfly-1` +0.37, +0.12, +0.02, +0.26 ms on `fft_killer_07`, `max_ans_zero_00`, `max_random_00`, `max_random_01`. The butterfly's earlier +0.30 on `max_random_00` did not reproduce. All four variants are within about 0.3 ms of the baseline; this is the noise floor of the method. Summary `padded-final-euler-summary.json`.
- The submit command for the combined candidate was refused by the permission classifier; the decision was put to okulkov.

### 5 Dec, late evening: 421839 accepted at 19 ms

okulkov answered "Submit it (Recommended)". **421839** (`billion-narrow-padded-centered-butterfly-1`, SHA-256 `580e3f4a…`): AC 48/48, **19 ms**, the first complex FFT strictly below 20 ms on `convolution_mod_1000000007` (lc-opt 22 ms). Against 421796: 15 cases faster, 21 tied, 12 slower. `fft_killer_07` 20 → 18, `max_ans_zero_00` 20 → 19, `max_random_00/01` 19, `random_00/01` 19 → 18/16. One unchanged-path case moved 9 → 18 (`small_and_large_03`), an outlier. Table `final-judge.json`.

The full-size random products sit near 19.4 ms, so a rerun of the same source can read 20. Do not resubmit it.

## State at hand-over

| Problem | Best | Submission | lc-opt |
|---|---:|---|---:|
| 1,000,000,007 | 19 ms | 421839 | 22 ms |
| 998244353 | 21 ms | 421627 | 12 ms |
| Large | 700 ms | 421837 | 418 ms |

Submissions this session: 421830 (26 ms, outliers), 421834 (20 ms), 421837 (Large, 700 ms), 421839 (19 ms). No Euler job is pending, no SSH failure occurred, nothing is committed. Scratch directories on Euler: `/cluster/scratch/okulkov/lc-fft-kernel-20261205-*` (five).

Open ideas, none started: a 998244353 port of the improved cubic path (at most 1–2 ms, needs the misrounding solved); a hybrid fixed/general reader for random inputs (about 0.25 ms); for Large nothing concrete beyond the 64 MiB already saved.

### 5 Dec, late evening: okulkov's decisions, experimental branch, 998244353 cubic port

- okulkov chose "Port cubic path to 998" for the remaining gaps, and for the commit question answered: "We probably should want to do it in a separate branch... And generally keep experimental branch for things like this...". The folder as of then is commit `e5cfcce` on the new local branch `experiment/complex-convolution` (parent `origin/main`, made with a temporary index; the shared checkout stayed on `codex/modint-input`; not pushed). Later files in this folder are not in that commit yet.
- Codex had already generated the 998244353 analog of the low-words cubic (`regular-wide-plane-{plain,conditional}` in the build cache, from `word-plane-wide.py`). The lift has no random seed, so the unchecked result is deterministic per binary. `regular-raw-seeds.py`: the plain interpolation misrounds two outputs on `fft_killer_05`; the sequential ("conditional") interpolation is exact on all 17 full-size cases, and with GCC 15.2 znver3 also on the padded `random_00/01` (`regular-cubic-padded-raw-gcc152.json`).
- `regular-cubic-port.py` adds the answer-buffer reuse and the zero padding; `regular-cubic-short.py` adds 421803's 8,192-point short-operand path and the assistance note. Final candidate **`regular-cubic-padded-short`** (SHA-256 `6809ce52…`). Checks: 53/53 official cases on znver3 and x86-64-v3 with bytes identical to 421627's source (`regular-final-official-*.jsonl`), 37 independent products, 14 adversarial/boundary shapes with and without entropy (`…-boundaries.json`), nine short-path boundary products (`…-boundary.json`).
- Euler job 23762503 (`regular-cubic`) times `regular-cubic-conditional-padded` and `-reuse` against 421627's source on 19 cases; collect with `python3 euler-stage.py regular-cubic collect`. If the dense cases gain, time the final candidate too and put the submission to okulkov (the classifier refuses unprompted submits): `python3 judge-claude.py convolution_mod regular-cubic-padded-short 53 submit`.
- Not ported to 998244353: composed half-block embeddings (changes the numerics, and the margin on this prime is thin) and the cubic-field certificate (`extension-check.hpp` is specific to 1,000,000,007).

### Large: where the time goes (Euler job 23760373, full-size cases)

Wall about 870 ms there, of which user 590–610 ms and kernel 250–275 ms; about 8,000 minor faults, 5,000 of them from the 320 MB input mapping (16-page fault-around). The kernel share is the 335 MB of `write`, first touch of about 670 MiB (two 256 MiB spectra, 64 MiB per operand, 31 MiB of tables) and the input mapping with its teardown. lc-opt pays the same input and output costs and peaks at 612 MiB, so its lead is user-side transform time.

Considered and not built, with the reason:
- Output through a mapping, `O_DIRECT`, `splice`: the earlier Claude session judged the mapping at 940 ms against 829; the others still copy into the page cache or wait for the disk.
- `MAP_POPULATE` on the input: neutral or slower in this job.
- Fewer fresh pages: after `large-park-right` every remaining buffer is live in both branches. The 31 MiB of root tables is the only block not forced by the algorithm, about 3–4 ms of first touch.
- Transform arithmetic: untouched this session. The September notes in the memory file list the kernels that were judged and rejected.

With the judge's run-to-run spread of about ±10 ms on the 680–700 ms cases, changes worth under 1% cannot be confirmed there.

### 5 Dec, about 23:50 CET: 998244353 cubic timing

Euler job 23762503 (eu-a2p-531, 30 rounds, 19 cases, baseline 421627's source `regular-bounded-packed`, about 27 ms wall): `regular-cubic-conditional-padded` saved 0.90–1.30 ms on the nine dense cubic cases (22–30 of 30 rounds faster each), 0.43–0.63 ms on the centered `fft_killer_02/04/06/08`, and 2.40 / 2.61 ms on `random_00/01`. Summary `regular-cubic-euler-summary.json`.

`regular-half-embedding.py` adds the forward-side composed embeddings (not the inverse side: the sequential interpolation has its own constants). `regular-half-cubic-conditional-padded-raw` is exact on all 19 dense cases with GCC 15.2 znver3 (`regular-half-cubic-raw-gcc152.json`). `regular-half-cubic-padded-short` (SHA-256 `230d24cf…`): 53/53 on both targets, 37 independent, 14 adversarial/boundary shapes, nine short-path products.

Euler job 23763163 (`regular-final`) compares `regular-cubic-padded-short` and `regular-half-cubic-padded-short` with the baseline on 23 cases (the four short-by-long ones included). Submit the better one once.

### 6 Dec, about 00:15 CET: 421847 accepted at 20 ms on convolution_mod

Euler job 23763163 (eu-a2p-529, a busier node, baseline about 29–30 ms): both final candidates ahead of 421627's source on the dense cases by 0.1–1.2 ms, on `random_00/01` by about 2 ms and on the four short-by-long cases by 6.1–6.9 ms (30/30 rounds). The half-embedding variant was equal or better on the three maximum cases. Summary `regular-final-euler-summary.json`.

okulkov answered "Submit it (Recommended)". **421847** (`regular-half-cubic-padded-short`, SHA-256 `230d24cf…`): AC 53/53, **20 ms** (previous best 21 ms, 421627; lc-opt 12 ms). 24 cases faster, 24 tied, 5 slower. `max_random_00` 21 → 18, `max_ans_zero_00` 21 → 19, `fft_killer_05` 21 → 17, `random_00/01` 20 → 16/18, the short-by-long cases 12/12/19/12 → 7/7/7/8 (lc-opt 8/8/7/9). The only case at 20 is `max_random_01`. Table `regular-cubic-judge.json`.

## State at hand-over (supersedes the table above)

| Problem | Best | Submission | lc-opt |
|---|---:|---|---:|
| 1,000,000,007 | 19 ms | 421839 | 22 ms |
| 998244353 | 20 ms | 421847 | 12 ms |
| Large | 700 ms | 421837 | 418 ms |

Submissions this session: 421830, 421834, 421839 (1e9+7), 421837 (Large), 421847 (998244353). Each submit command was refused by the auto-mode classifier until okulkov approved it in a prompt; the first two went through unprompted. No Euler job is pending and no SSH failure occurred.

Not done for 998244353: the inverse-side embedding composition and the cubic-field certificate (each worth 0.1–0.3 ms on 1e9+7). `max_random_01` at 20 ms is the case to move for 19.

### 6 Dec, afternoon: okulkov's direction and first analysis

okulkov (6 Dec, prompt answer): "Investigate 998 and large kernels more". Profile job on Euler: `/cluster/scratch/okulkov/lc-fft-prof-20261206` (`prof.sbatch`; user-side `perf stat` and `perf record` of our two solvers and lc-opt's 409465 / 409657 on `max_random_01` and Large `max_random_00`).

Density argument (reasoning, not measured): a product of length 2^20 costs the Gaussian path 4 x 2^18 complex points per transform (2 reals per output coefficient) and the cubic path 3 x 2^18 (1.5 reals). Rounding error grows like sqrt(n) B^2 2^-53 for lifted digits of size B, and the cubic at 2^19 already sits at the edge (the plain interpolation misrounds on one official case), so a quartic field or a cubic on Large (sqrt(32) more error at n = 2^24) is out. Fewer points per coefficient is closed; what is left is the cost per point (kernel), the lift and interpolation, and I/O.

### 6 Dec: user-side profiles against lc-opt (Euler job 23819870, eu node EPYC 7763, `perf` user events only)

998244353, `max_random_01`, user cycles per run (30 runs): ours `regular-half-cubic-padded-short` 42.3 M, previous `regular-bounded-packed` 47.6 M, lc-opt 409465 22.2 M.

| Part | Ours (M cycles) | lc-opt |
|---|---:|---:|
| Transforms (nine of 2^18 complex points) | 16.3 | NTT total about 14.0 |
| Leaf products (`dot_fused16`) | 5.2 | included |
| Cubic lift + interpolation (`cubic_fft::multiply`) | 9.0 | none |
| Check (`fold_four`, twice) | 2.9 | none |
| Parse | 3.9 | 3.4 |
| Format | 2.2 | 2.2 |

So the transforms cost 21.5 M against 14 M (1.5x), and lift, interpolation and check add 11.9 M that an NTT does not have. I/O is equal. Halving the 11.9 M would give about 36 M cycles, roughly 17 ms; matching 12 ms would also need the transforms 1.5x faster.

Large, `max_random_00`: ours 2,047 M user cycles, lc-opt 952 M. Ours: in-cache transforms 33.5%, leaf products 14.8%, sweeps 15.0%, `cache_product` 7.2%, projection/recombination (`mul_branches`) 12.2%, lift (`fill`) 5.2%, parse 6.0%, format 4.4%. Transform work alone (about 1,440 M) exceeds lc-opt's whole run.

The cubic's lifted digits are about 2^19–2^20 (plane constants 2^-12 times 31-bit words), so it has no precision slack; the Gaussian path on Large has about five bits (worst error 0.0156 at 2^24 per the September notes). A cubic or any denser packing on Large is therefore out.

### 6 Dec: cubic-field certificate for 998244353

`t^3 - t - 2` has a root modulo 998244353; `t^3 - t - 1` is irreducible (gcd with `t^p - t` has degree 0, script inline in the session). `regular-certificate.py` builds `regular-certified-cubic-padded-short` (SHA-256 `0232053f…`). `regular-certificate-probe.py`: accepted on all 11 cubic-path dense cases, rejected 66/66 planted single-coefficient corruptions with correct output through the fallback. 53/53 on both targets, 37 independent, 14 adversarial/boundary, nine short-path products. Euler job 23820214 (`regular-certified`) times it against 421847's source.

Result (Euler job 23820214, eu-a2p-528, 40 rounds, 19 cases, baseline 421847's source at about 24 ms): the certificate variant changed the dense cases by −0.24 to +0.36 ms, with `max_random_00/01` at −0.21 each (16–19 of 40 rounds faster). No gain; not submitted. The same job reconfirms 421847 against the 21 ms source: 1.0–1.5 ms ahead on the maxima, 2.3–2.7 ms on `random_00/01`. Summary `regular-certified-euler-summary.json`.

Untried, with expected value: computing the right operand's three embeddings in one pass needs a fifth 4 MiB spectrum (about +0.6 ms of first touch for about −0.4 ms of arithmetic; Codex's schedule variants on 1e9+7 were mixed for the same reason).

### 6 Dec: lift restructuring on 998244353 (okulkov chose "Restructure the 998 lift"), both variants negative

Generator `regular-lift-once.py`; both variants produce bytes identical to 421627's source on 53/53 cases, znver3 and x86-64-v3.

- `regular-lift-once-cubic-padded-short`: both complex inputs of the right operand in one pass, with a fifth 4 MiB spectrum. Euler job 23821074 (eu-a2p-514, 40 rounds, baseline 421847's source): −0.17 to −0.49 ms on all eleven cubic-path dense cases (10–16 of 40 rounds faster). Slower.
- `regular-lift-order-cubic-padded-short`: complex products first, then the real product in the two freed spectra, so the right operand's complex parts are formed once and no extra buffer is needed. Euler job 23821380 (eu-a2p-529, a loaded node, baseline about 30 ms, unchanged cases scatter by ±0.5 ms): −0.95 to +0.52 ms on the cubic cases, `max_random_00` +0.15, `max_random_01` −0.50, `random_00/01` −0.54 / −0.95. No consistent gain.

Neither was submitted. Best on convolution_mod stays 20 ms (421847).

okulkov also answered "Push it" for the branch: `experiment/complex-convolution` was pushed to origin at `b75c4bd` (verified with `git ls-remote`). Commits after that are local until he says otherwise.

## SSH hold on Euler (7 Dec 2026, about 00:40 CET)

The coordinator reported that another session got `Permission denied (publickey,keyboard-interactive)` from euler.ethz.ch and the local `euler` ControlMaster is gone. No Euler connection from this session until okulkov confirms access is restored. This session had no Euler job pending at that time.

The hold was cleared on 7 Dec (SESSION-RULES.md: okulkov answered "Restored, try once" to the coordinator, whose recovery connection succeeded).

### 7 Dec: okulkov's answers, push, and the next round

okulkov (7 Dec, prompt answers): "Keep trying on both" (998244353 and Large) and "Yes, push it (Recommended)". `experiment/complex-convolution` pushed to origin at `1dd0c65` (verified with `git ls-remote`).

Judge spread on 421847: one case at 20 ms (`max_random_01`), four at 19, `max_random_00` at 18. The same input class reads 18 and 20, so the headline is within judge noise of 19.

998244353 lineage against the 1e9+7 one: the port lacked Codex's phase-shifted radix-four butterflies on the three cubic products (+0.3 to +0.47 ms there in job 23760619, not reproduced on `max_random_00` in 23761255). The writer has no width scan on this prime, so `padded-narrow.py` has nothing to port.

- `regular-centered-butterfly.py` builds `regular-butterfly-cubic-padded-short` (SHA-256 `14542a26…`) and the unchecked `regular-butterfly-cubic-conditional-padded-raw`. GCC 15.2: the raw build is exact on all 19 dense cases (`regular-butterfly-raw-gcc152.json`); the release passes 53/53 on znver3 and x86-64-v3 with bytes identical to 421627's source (`regular-butterfly-official-*.jsonl`), 37 independent products, the boundary shapes and nine short-path products.
- Euler job 23936629 (`regular-butterfly`, 40 rounds, 19 cases) times it against 421847's source. Collect with `python3 euler-stage.py regular-butterfly collect`.
- A diagnostic packet `regular-nocheck` (421847's source against the unchecked build, to price the verification) was staged in `/cluster/scratch/okulkov/lc-fft-kernel-20261205-86c4de2482d0` but not submitted: `euler-stage.py` refuses to queue a second `lc-fft-kernel` job. Relaunch it with a different `--rounds` once the first job is done.

Density, in general form (reasoning): lifting to a degree-d number field through k primes above p costs d reals per k output residues with digits of size p^(k/d); the rounding error grows like sqrt(n) times the squared digit. Gaussian is (2,1), the cubic (3,2). At n = 2^24 the Gaussian path has about five bits left, which allows k/d up to about 0.58; the next fractions above 1/2 with small d are 3/5 and 4/7, both over that before their worse lattice constants. A real digit split with products modulo X^n - i needs 4 forward and 3 inverse transforms against 6. So on Large the number of transformed points is at its minimum, and what is left is cycles per point.

Result of Euler job 23936629 (eu-a2p-534, 40 rounds, baseline 421847's source at about 26 ms): `regular-butterfly-cubic-padded-short` gained +0.05 to +0.55 ms on most dense cases (`max_ans_zero_00` +0.39, 28/40) but 0.00 and +0.06 on `max_random_00/01`, the cases that set the headline. Within noise; not submitted on its own. Summary `regular-butterfly-euler-summary.json`.

`regular-block-product.py` ports Codex's blocked product (`product_blocks`: forward, pointwise and inverse transform per in-cache block) to the three cubic products, for all three, the two complex ones only, or the real one only. GCC 15.2 znver3: unchecked builds exact on all 19 dense cases (`regular-blocks-raw-gcc152.json`), releases 53/53 identical to 421627's source (`regular-blocks-official-zen.jsonl`). Euler job `regular-blocks` times them against 421847's source.

Result of Euler job 23940634 (eu-a2p-523, 30 rounds, baseline 421847's source at about 26.5 ms): all three blocked variants within ±0.3 ms on every case, no consistent sign (`max_random_00/01`: all −0.10/−0.12, complex +0.08/+0.09, real −0.16/+0.12). No gain; not submitted. Summary `regular-blocks-euler-summary.json`.

Large: in 421837 ten cases lie between 678 and 700 ms, so the headline moves only with a change worth well over 10 ms on all dense cases. No lever of that size is known: points per coefficient are at the minimum (density note above), and the September record lists the judged kernel, fusion, prefetch, radix and threading variants as rejected.

### 7 Dec, evening: okulkov "Then investigate more and find the lever"; phase clocks and three probes

Phase clock, 998244353 (`regular-phase-clock.py`, rdtsc marks, Euler job 23943750, 40-run medians, `max_random_01`, TSC ticks): parse 6.9 M, lift of a with first touch of three spectra 4.8 M, lifts of b 2.9 M in total, six forward transforms 1.7–1.8 M each, three inverse+leaf 3.3 M each, interpolation 5.0 M, check 2.8 M, format and write 15.2 M (mostly kernel; perf counted 2.2 M user cycles). Peak RSS 35.7 MB against lc-opt's 22.9 MB on the same input.

Euler job 23945422 (eu-a2p-527, 30 rounds, baseline 421847's source at about 26.8 ms):
- `regular-stream-fill-cubic-padded-short` (non-temporal stores for the three a-side spectra): 1.6–2.3 ms slower on every cubic case. The spectra are reused from L3; keeping the working set cached is worth about 2 ms.
- `regular-early-fold-cubic-padded-short` (fold a and b right after padding; same points, same bound; probe: 11/11 accepted, 66/66 planted corruptions rejected, `regular-early-fold-probe.json`): within noise (+0.03 and +0.41 on the maxima).
- The unchecked build (upper bound only, not a candidate): 0.7–1.5 ms faster. The check costs about 1 ms, and it is arithmetic, not memory (the early fold did not help).

Phase clock, Large (`large-phase-clock.py`, library checkpoints, CPU time, Euler job 23945642, 8-run medians, `max_random_00`): blocks with leaf products 334 ms, format and write 177, sweeps 114 + 51, lifts 113 (including first touch of 512 MiB of spectra, about 45 ms), parse 84, recombination 51; wall 945, sys 255. The 512 MiB of spectra are the minimum for a 2^25 product in doubles, and the word arrays cannot live inside them because a is lifted once per branch. No lever of the required size (more than 10 ms on all ten heavy cases) is visible.

Remaining 998244353 options: (1) a single remainder over F_(p^2) for the check, halving its multiplications (at most about 0.5 ms) but weakening the false-accept bound from about 2^-63 to about 2^-46 per wrong product; (2) folding a and b inside the lift loops and c inside the interpolation, same bound, at most about 0.5 ms and only if those loops have spare integer throughput.

### 7 Dec, night: okulkov "Both, then judge"; fused and F_(p^2) checks, no gain

`regular-fused-check.py` builds `regular-fused4-cubic-padded-short` (a and b folded inside their first lift loops, the answer folded right after the interpolation stores it; four F_p points, released bound), `regular-fused2-cubic-padded-short` (the same with one point of F_(p^2) = F_p[t]/(t^2-3), bound about 2^-46) and `regular-ext2-cubic-padded-short` (separate passes, F_(p^2) point). Checks: 53/53 identical on znver3 (all three) and x86-64-v3 (fused4, fused2), 37 independent products, boundary shapes, nine short-path products; `regular-fused-probe.py`: 11/11 exact answers accepted and 88/88 planted corruptions (first and last word of every answer quarter included) rejected for each (`regular-fused-probe.json`).

Euler job 23948179 (eu-a2p-526, 40 rounds, baseline 421847's source at about 25.8 ms): fused4 −0.21 to −0.88 ms on the cubic cases (slower), fused2 −0.32 to +0.14 (noise), ext2 −0.35 to +0.00 (noise or slower). The lift and interpolation loops have no spare integer throughput, and halving the fold multiplications buys nothing measurable. Nothing submitted: no variant beats 421847.

Conclusion for 998244353 within this design: the check's 1 ms cannot be cut without dropping verification; the transforms run near their floor; the spectra must stay cached. 20 ms (421847) stands.

### 7 Dec, evening: okulkov "Keep investigating"; Large output path

`io-bench/large-write-bench.cpp` reuses the Large `fields10` formatter on 2^25 − 1 random residues (335 MB). Euler job 23950048 (EPYC 7763, kernel 5.15, 5 rounds, log `io-bench/io-23950048.log`): formatting alone 24–31 ms. Format plus write to tmpfs: 171–207 ms with 256 kB writes (the current size), 164–203 ms with 4 MB, 178–238 ms with 32 MB; almost all of it is `sys`. The same to the node's local XFS: 280–660 ms, very noisy. So about 150 ms of the 177 ms is the kernel's page-cache copy, which user code cannot shorten (lc-opt pays it too). Variable-width output would save about 1% of the bytes (about 1.5 ms). A 4 MB write size might gain a few ms on tmpfs; that is inside the judge's spread (678–700 ms on the heavy cases), so a judge probe could not resolve it. No lever above 10 ms here.

okulkov then chose "Large transforms" (keep going on the transform kernels). Before starting, the September record was re-read. The reports `.verify-helper/cache/fft-{kernel-search,sub800,axis,scaled,continue}-20260919/REPORT.md` cover:
- 36 generated fused-leaf schedules, including an annealing register-allocation and spill search;
- 24 generated butterfly functions;
- scaled conjugate-pair split-radix (Johnson–Frigo), much slower;
- shear rotation axes (judged at 837 against 841, heavy median worse);
- compact tables (judged);
- Karatsuba schedules, tail fusion, sweep constants, cached lifts and packed integer lifts.
None gave a judge gain. Rough floor estimate (reasoning): the in-cache blocks do about 1.6e9 complex point-levels in about 686 M cycles, roughly 0.43 cycles each, about 60–70% of Zen 3's AVX2 FP peak at 4.25 N log N flops. A 10–15% kernel gain is the most plausible ceiling, about 30–40 ms on the judge, and the September searches did not find it. The leaf (`dot_fused16`) is a radix-4 level on each operand, a 4-coefficient Karatsuba and an inverse level, so it is not an oversized schoolbook leaf.

okulkov: "Try anyway". Radix-8 in-cache passes had not been tried (September only used radix-8 in the sweeps). By the per-pass floor (reasoning), radix-4 is bounded by one 256-bit store per cycle and two FADD pipes at about 0.25 cycles per point-level; radix-8 with adds moved onto the FMA pipes would be about 0.2. `radix8/passbench.cpp` times one pass of each, with and without the balanced adds, in L1, L2 and 4 MB buffers. Euler job 23952532 (EPYC 7763, GCC 15.2 static, 3 rounds, `radix8/pb-23952532.log`), median TSC ticks per point-level:

| buffer, stride | r4 | r4 balanced | r8 | r8 balanced |
|---|---|---|---|---|
| 32 KB, 64 | 0.332 | 0.346 | 0.318 | 0.334 |
| 32 KB, 8 | 0.324 | 0.374 | 0.330 | 0.336 |
| 512 KB, 512 | 0.366 | 0.378 | 0.357 | 0.388 |
| 512 KB, 32 | 0.399 | 0.417 | 0.383 | 0.382 |
| 4 MB, 2048 | 0.358 | 0.374 | 0.395 | 0.391 |

Radix-8 spills (21 stack references in its loop) and lands within ±5% of radix-4; balancing adds onto FMA pipes is slower everywhere. At most a few percent on the in-L2 levels, about 1% of the run: not worth porting into the recursion.

okulkov: "You're too eager to give up, surely there are more things we can try." Output write size on a disk filesystem: the judge's stdout is a regular file (September note on `judge.go`), and recent kernels give ext4 large folios, which tmpfs and Euler's 5.15 do not show. Local ext4, kernel 7.3, `io-bench/lwb-gcc152 both`, 6 interleaved rounds (diagnosis only): wall median 91.7 ms with 256 kB writes, 80.7–81.1 with 1, 2, 4 and 8 MB (sys 69.4 against 56.5–64.9). `large-park-right-w1m` = `large-park-right` with `fields10::kBlock` 25600 → 102400 (1 MB per write). GCC 15.2 znver3: 54/54 official cases checked, output bytes identical to `large-park-right` on every case (`park-right-w1m-official.jsonl`). Whether the judge's kernel and filesystem reward it can only be seen with a judge probe.

okulkov approved one probe. **422189** (`large-park-right-w1m`): AC, **707 ms**. Against 421837 the 14 heavy cases are a median +10.5 ms (12 slower, sum +142 ms); the 40 light cases sum +34 ms. 1 MB writes are slower on the judge; the local ext4 gain does not carry over. Rejected. `large-stream-lower.py` (on w1m) and `large-stream-lower-256k.py` (on `large-park-right`, 2^14-word chunks) stream the lower half of the answer from the second branch's recombination straight to the formatter, skipping 64 MiB of word stores and reloads. The w1m-based build checks 54/54, output bytes identical (`park-right-stream-official.jsonl`). Euler job 23954736 times w1m-stream against w1m.

Streamed lower half, Euler (12 paired rounds, 10 ms timer resolution): on w1m (job 23954736) −10, −10, +20 ms on max_random_00/01, max_ans_zero_00; on 256 kB writes (`large-park-right-stream`, job 23955536, 54/54 identical in `park-right-stream256-official.jsonl`) −10, 0, 0 ms with 7/12, 3/12, 3/12 faster. Noise; not worth a probe on its own.

Prepared, not submitted: `large-park-right-w128k` (kBlock 12800, 128 kB writes, text stays in L2; motivated by 1 MB being +10 ms on the judge). 54/54 identical (`park-right-w128k-official.jsonl`). Needs okulkov's approval for a probe: `python3 judge-claude.py convolution_mod_large large-park-right-w128k 54 submit`.

okulkov approved the 128 kB probe. **422195** (`large-park-right-w128k`): AC, **701 ms**. Against 421837 the 14 heavy cases are a median +4 ms (1 faster, sum +61); the 40 light cases sum +24 ms (same-hour drift, similar to 422189's +34). Neutral to slightly worse. The write size of 421837 (256 kB) stays; the output path is closed.
