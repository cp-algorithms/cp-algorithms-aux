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

### 6 Dec, early: two 1e9+7 submissions, headline still 20 ms

- **421830** (`billion-stacked-reuse-release`, SHA-256 `c86caf41…`): AC, 26 ms. The two cases that set 20 ms in 421796 (`fft_killer_07`, `max_ans_zero_00`) took 18 ms. The 26 ms came from `fft_killer_06` (16 → 26) and `medium_02` (1 → 12), both on unchanged code: judge outliers. `random_01` took 20 on the old unequal-size path. Per-case table: `stacked-reuse-judge.json`. Before posting: stress products on this variant passed, x86-64-v3 build passed 48/48, and the release differs from the tested build only by a header comment (identical `.text`, `.rodata`, `.data`).
- **`billion-stacked-reuse-padded`** (`padded-cubic.py`): unequal operands of a 2^20-point product are zero-padded to 2^19 words and take the cubic path. Euler job 23759670 (eu-a2p-532, 30 rounds, 19 cases incl. `random_00/01` sent as extras): `random_00` +2.26 ms, `random_01` +2.14 ms (29/30 rounds each) against 421796; dense cases +0.5 to +0.9 ms as before. Checks: 48/48 on znver3 and x86-64-v3, 37 independent products, nine unequal boundary shapes with and without entropy (`…-padded-boundaries.json`), six stress products.
- **421834** (padded, SHA-256 `6addbf4c…`): AC, **20 ms**. 22 cases faster, 15 tied, 11 slower than 421796. Every case is at 19 ms or below except `max_random_00` at 20 (it was 19 in 421796 and 421830). `random_00/01` 19 → 18, `fft_killer_07` 20 → 17, `max_ans_zero_00` 20 → 19. Table: `padded-judge.json`.

So the full-size random product sits on the 19/20 boundary. Another 0.5 ms on that case is needed for a reliable 19. A `perf` profile of the padded binary on Euler was started to find it (script in the session scratchpad, output in the `lc-fft-kernel-20261205-e3f701f3d2e9` scratch directory as `perf-<job>.log`).

Large inputs are not on Euler (no `in/large` under any `lc-fft-*` scratch directory), so timing `large-park-right` needs an upload of about 320 MB per case.

### 6 Dec: Large `large-park-right`, timed, not submitted

Euler job 23760373 (eu-a2p-528, 12 rounds, three full-size inputs uploaded with the packet, 144 hashed runs; `large-park-euler-summary.json`). Against 421657's source (about 870–880 ms wall there): `large-park-right` paired medians +8.2, +2.1, +10.0 ms on `max_random_00`, `max_random_01`, `max_ans_zero_00`, but only 7/12 rounds faster on each, so the evidence is weak. `MAP_POPULATE` variants were neutral or slower; drop them. Checks for `large-park-right` (SHA-256 `9ce9ad81…`): 54/54 official cases on znver3 and x86-64-v3 with bytes identical to 421657 (`park-right-official-zen.jsonl`, `park-right-official-v3.jsonl`). The parked path only exists at n = m = 2^24, which the official maximum cases cover; no smaller independent product reaches it.

The submit command `python3 judge-claude.py convolution_mod_large large-park-right 54 submit` was refused by the session's permission classifier on 6 Dec, so the decision was put to okulkov.

### 6 Dec: radix-four butterflies on the padded release

`padded-centered-butterfly.py` applies Codex's `short-centered-butterfly.py` to `billion-stacked-reuse-padded`. Both modes pass 48/48 (znver3, `padded-butterfly-official-zen.jsonl`). Euler job 23760619 times them on the four key cases, 40 rounds; collect with `python3 euler-stage.py padded-butterfly collect`.

### Profile of the padded release (Euler, user time only, `max_random_00`)

Transforms about 39%, pointwise products 12.5%, cubic lift and interpolation 19.4%, input parsing 8.8%, output formatting 5.3%, certificate 5.2%. Random inputs contain about 10% tokens shorter than nine digits, so the fixed-width reader stops within the first block and the general parser reads the rest; `fft_killer_*` inputs are all nine digits. This accounts for the roughly 0.7 ms by which `max_random_*` trails `fft_killer_*`. A hybrid reader was estimated at 0.25 ms at best and not built.

### 6 Dec: butterflies positive, combined candidate prepared; Large posted

- Euler job 23760619 (eu-a2p-513, 40 rounds, four key cases, baseline padded release): `billion-padded-centered-butterfly-1` +0.37 (31/40), +0.30 (23/40), +0.47 (31/40) ms on `max_ans_zero_00`, `max_random_00`, `max_random_01`, and −0.02 on `fft_killer_07`. Mode 2 is weaker. Summary `padded-butterfly-euler-summary.json`.
- `padded-narrow.py` tracks the largest output word during interpolation so the writer skips its width scan. `narrow-wide-check.py` forces ten-digit outputs on full-size and padded shapes.
- Combined candidate `billion-narrow-padded-centered-butterfly-1` (SHA-256 `580e3f4a…`): 48/48 on znver3 and x86-64-v3 (`final-official-zen.jsonl`, `final-official-v3.jsonl`), 37 independent products, nine boundary shapes, five ten-digit checks, six stress products. Euler job 23761255 (`padded-final`) compares it with the padded release; if it holds its gain on `max_random_00`, submit it once with `python3 judge-claude.py convolution_mod_1000000007 billion-narrow-padded-centered-butterfly-1 48 submit`.
- Large: okulkov answered "Submit it (Recommended)" to the prompt for `large-park-right` on 6 Dec. Posted once as **421837**. Collect with `python3 judge-claude.py convolution_mod_large large-park-right 54 watch`.

### 998244353 against lc-opt (judge case times, 421627 vs 409465)

All dense cases take 20–21 ms against 11–12 ms. The short-by-long cases of 421803 are already at 7 ms against 7–9. The 1e9+7 cubic path now runs the same-size product in 18–19 ms, so porting it to 998244353 could gain 1–2 ms at most, and Codex found the cubic's raw answers misround on that prime (34 outputs over five inputs), which forces the fallback. No route to 12 ms with double-precision transforms is in sight; the difference is transform arithmetic (about 12 ms against 3.5 ms in Codex's matched profile).

### 6 Dec: Large 421837 accepted at 700 ms; final 1e9+7 timing

- **421837** (`large-park-right`): AC 54/54, **700 ms** (previous best 701). `max_random_00` 701 → 695, `max_random_01` 700 → 697, `max_ans_zero_00` 697 → 698. The headline case was `fft_killer_01` at 700 (683 in 421657), which does not use the changed path. Thirteen other heavy cases: median change 0. Table `park-right-judge.json`. The gain is a few ms on the two random maxima and within the judge's run-to-run noise overall.
- Euler job 23761255 (eu-a2p-534, 40 rounds, key cases, baseline padded release 421834): combined candidate `billion-narrow-padded-centered-butterfly-1` +0.37, +0.12, +0.02, +0.26 ms on `fft_killer_07`, `max_ans_zero_00`, `max_random_00`, `max_random_01`. The butterfly's earlier +0.30 on `max_random_00` did not reproduce. All four variants are within about 0.3 ms of the baseline; this is the noise floor of the method. Summary `padded-final-euler-summary.json`.
- The submit command for the combined candidate was refused by the permission classifier; the decision was put to okulkov.

### 6 Dec: 421839 accepted at 19 ms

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
