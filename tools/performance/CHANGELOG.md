# WGS performance log

Base revision `cfd7a2c3a839642b575427012d50453721ff1394` on `radiseq-3.0-dev`.

## Phase 1 · Build variants and CPU profiling

- Keep the normal build and its flags. Isolate portable GCC -O3, native,
  native with link-time optimization, and gprof binaries in separate directories.
- Disable floating-point contraction for native builds. Keep RNG algorithms,
  seed assignment and probability tables unchanged.
- Use gprof only for attribution. Exclude instrumentation from throughput results.

## Phase 2a · FASTQ quality encoding

- Capture the quality length, grow each destination once and convert contiguous
  Phred scores to ASCII in place. Preserve one newline per FASTQ record.

## Phase 2b · Reuse read templates

- Refill per-worker, per-mate strings from the immutable segment. Swap the
  reverse complement with a separate reusable buffer. Keep the original
  template bounds, orientation decisions, artifacts and indel processing.

## Phase 2c · Reuse read identifiers

- Build the shared chromosome and segment prefix once per job. Append the
  decimal fragment index with C++17 to_chars using a buffer large enough
  for any signed fragment count. Keep mate suffixes and record order unchanged.

## Phase 2c decision · Restore the phase 2b implementation

The ID experiment lost three of five paired rounds to the template buffer
build, with a 1.20% lower median. The small difference could reflect noise.
Retain the original ID code for simplicity. Commit f21282c remains an
experiment in the six-build script. The checked-out engine matches 137c57d.

## 2026-12-20 · Matched benchmark and regression results

GCC 14.2, AMD EPYC 9V74 virtual machine, CPUs 0–7, four read workers.
RadiSeq-Bench v1.1 quick, synthetic 30 Mb reference with 16 contigs, 10×,
1,000,000 pairs per trial at 2 × 150 bp, HiSeq2500_v150, bulk WGS,
uncompressed FASTQ, 4,096 fragments per job, automatic in-flight limit,
96 MiB segment budget. Each pass used all six builds in shuffled order
(order seed 83). Seed 424242 was the warmup, 424243–424247 were timed.
Throughput includes startup and output. Validation ran after the timer.

| Cumulative stage | Median Mb/s | Range Mb/s | vs prior | Median CPU s | Median peak RSS MiB |
|---|---:|---:|---:|---:|---:|
| Portable -O3 | 95.00 | 78.14–98.36 | — | 10.13 | 184.64 |
| Native | 98.95 | 87.12–104.41 | +4.16% | 9.41 | 184.73 |
| Native + LTO | 97.15 | 84.45–106.68 | −1.82% | 10.00 | 183.16 |
| Quality encoding | 99.49 | 87.61–106.53 | +2.41% | 9.72 | 183.23 |
| Template buffers (retained) | 102.31 | 88.25–107.85 | +2.84% | 9.43 | 186.69 |
| ID experiment (reverted) | 101.08 | 85.07–103.25 | −1.20% | 9.48 | 185.32 |

The retained build beat the portable baseline in 5/5 matched trials
(+4.23% to +12.94% per pair, +7.70% comparing medians). Median peak RSS
rose by about 2 MiB. Ranges overlap. Five trials on a shared VM give limited
evidence for individual steps. In particular, LTO alone was inconclusive.
Phase 2 was tested cumulatively with LTO. The same engine without LTO is
available via PERF=native. Repeat on the 7700X before publishing comparisons.
The 120 Mb, 20× desktop workload is a separate experiment.

- All 36 runs passed the manifest and FASTQ audits. For every seed, SHA-256
  matched for R1 and R2 across all six builds. The selected executable also
  matched the rebuilt branch binary by SHA-256.
- 72 additional simulations passed exact decompressed replay. Four fixtures
  cover single and bulk cells, single and paired ends, 37/149/150 bp, gzip,
  ambiguous bases, mixed orientations, artifacts, elevated indel rates and
  73-fragment jobs. Each used all six builds at 1, 4 and 8 threads.
- Both default and selected LTO builds passed the sequencing, genome edit map,
  SDD edit map, simulation modes, mutation replay, INDUCE-seq and release safety
  tests. GCC reported 32-byte and 64-byte vector paths at sequencing.cpp:123
  in the native compilation diagnostic.
- Single-worker gprof samples on a separate 6 Mb, 12× workload attributed
  30.06% to quality sampling, 34.36% to base-call errors and 16.56% to
  reverse complements before phase 2. The retained build showed 39.47%,
  32.24% and 20.39%, respectively. These are shares of separate short
  instrumented runs. Inlining and sampling affect attribution.
- The five-tool wrapper passed a mocked configuration test. No cross-tool
  timings were collected in this experiment. The wrapper excludes wgsim,
  Sandy and classic ART while keeping art_modern.

[Raw trial metrics and digests](results/epyc-quick.csv) ·
[Build hashes and schedule](results/epyc-quick.json)

## Phase 3 · Alternative empirical quality samplers

- Keep the phase 2 integer CDF as the source of truth. Select binary search,
  AVX2 threshold comparison or integer Walker alias once per profile. Record
  the resolved sampler in simulation_manifest.json.
- AVX2 compares eight signed 32-bit thresholds at a time. Keys fit in 24 bits.
  Take the first matching lane and continue across blocks for wider profiles.
  Auto selection falls back to binary search without CPU and compiler support.
- Walker alias collapses repeated scores and pads to a power of two up to 128.
  The 10,000,000 possible inputs divide evenly. Low bits select the column
  and remaining bits select its ticket. Both optimized paths use the original
  uniform integer draw. Walker remaps draws, so later error decisions and
  fragment streams can change. It remains opt-in.

### Phase 3 tests and runner

- Add a sampler test to make test. Compare every integer interval endpoint
  and independently reconstruct probability masses from the alias columns.
  Check RNG consumption, multi-block rows, repeated scores and zero mass.
- Add a three-method driver using a separately built, pinned phase 2 executable.
  The existing six-build runner remains available. Run paired FASTQ audits,
  exact replay and a separate one-worker sampling benchmark with checksums.

### 2026-12-20 · Phase 3 measurements

Phase 2 commit fd67f5e and phase 3 engine a145982 were built with GCC 14.2
and identical native LTO flags on the AMD EPYC 9V74 VM. RadiSeq-Bench v1.1
quick used CPUs 0–7, 96 MiB segment budget, 30 Mb synthetic reference at 10×,
one million PE150 pairs, HiSeq2500 v150 and plain FASTQ. Each pass used the
same seed for all methods in shuffled order. Seed 424242 was the warmup.
Seeds 424243–424247 contributed to the medians. Re-measure the baseline for
each experiment. Earlier 7700X runs at 16 CPUs and 120 Mb are separate.

| Method | Median Mbp/s | Range | vs binary | Wall s | CPU s | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| Phase 2 binary | 95.56 | 94.70–103.67 | — | 3.139 | 10.27 | 185.20 |
| AVX2 | 124.73 | 107.78–135.34 | +30.52% | 2.405 | 6.66 | 188.89 |
| Walker alias | 122.45 | 111.13–126.38 | +28.14% | 2.450 | 6.91 | 185.92 |

Both optimized methods beat binary search in all five timed passes.
AVX2 beat Walker in two of five matched passes despite a higher median.
Their trial ranges overlap. Keep AVX2 as the automatic path for exact
seeded compatibility. The benchmark does not establish a reliable speed
difference between AVX2 and Walker. Keep Walker available for experiments.

| Current build, million quality draws/s | R1 | R2 |
|---|---:|---:|
| Binary | 87.88 | 82.22 |
| AVX2 | 219.82 | 216.20 |
| Walker alias | 207.96 | 207.74 |

These separate single-worker medians include RNG, filling the quality
vector and computing a checksum. Each trial drew 30 million scores per mate.

All 18 end-to-end runs passed the FASTQ and manifest audits. Both AVX2 mate
hashes matched phase 2 at every seed. The five timed alias trials differed
from the matched binary runs by at most 0.0004 in reported mean Q and
0.0029 percentage points in Q30. Exact per-score mass checks covered 1,568
cycles in 14 profiles plus 82 synthetic cases. The latter include all widths
1–80, repeated scores, zero mass and one-ticket bins. All 60 replay simulations
passed with single/bulk, SE/PE, indels, artifacts, mixed orientations, gzip
and 1/4/8-thread budgets. Walker reproduced its own output at each budget.

[Raw trials](results/phase3-trials.csv) · [Summary](results/phase3-summary.csv) ·
[Isolated draw timings](results/phase3-micro.csv) · [Experiment metadata](results/phase3-experiment.json)

All three explicit methods passed make test, simulation modes, mutation
replay, release safety and INDUCE-seq integration checks. A portable build
with AVX2 disabled selected binary automatically, reproduced the binary
R1 checksum and rejected explicit AVX2. Invalid settings were rejected.
The complete phase3.sh workflow passed a separate one-repeat smoke check
in a fresh worktree. Both rebuilt executable digests matched this study.
Smoke timings are excluded from the performance results.

## Phase 4 · Reverse complementation

User-reported Ryzen 7 7700X phase 3 measurements on the desktop benchmark
were 334.64 Mbp/s for binary search, 414.87 for AVX2 (+23.97%) and
416.10 for Walker alias (+24.34%). Keep the replay-compatible AVX2 quality
sampler fixed for the reverse-complement experiment.

- Add runtime scalar, 32-byte AVX2 and 64-byte AVX-512F/BW paths. Record
  the selected path in the manifest. Check full input bytes after the
  low-nibble shuffle so only uppercase A, C, G and T count as known.
- Keep reference GC and known-base counts separate from the read-only
  transformation. Overlap the last vector without double counting.
- Pin the phase 3 executable for the control and preserve the earlier
  phase 3 experiment by forcing scalar reverse complementation there.

### Phase 4 validation workflow

- Check independent nucleotide and count oracles, unaligned slices, 256
  possible input bytes, every length 0–513, a long uneven sequence, output
  canaries and Linux guard pages. Test both counted and uncounted operations.
- Add phase4.sh to build the exact phase 3 control and current candidate,
  check replay, compare FASTQs for each seed, and separately time the
  public function on reads and on longer inputs with reference statistics.

### Phase 4 selection

Use AVX2 by default when available. It had the higher end-to-end paired
read median in the seven-round experiment. Keep AVX-512 available explicitly
for evaluation, especially with longer sequences. Only the preference in
auto selection changed after timing. Explicit kernels are unchanged.

### 2026-12-20 · Phase 4 measurements and validation

On the AMD EPYC 9V74 VM, GCC 14.2, -O3 native LTO, CPUs 0–7, 96 MiB
segment budget and 4,096 fragments per job. All methods used the phase 3
AVX2 quality sampler. The control was the original executable from 2b4e72c.
The candidate used 251f628 with explicit method selection. The quick
RadiSeq-Bench workload used a 30 Mb synthetic reference, 10× coverage,
HiSeq2500 v150, 1,000,000 pairs of 150 bp per mate and plain FASTQ.
Warmup seed 424242 was excluded. Seven shuffled passes used seeds
424243–424249 with all three methods in each pass.

| Reverse complement | Median Mbp/s | Range | vs scalar | Wall s | CPU s | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| Phase 3 scalar | 116.74 | 113.02–123.99 | — | 2.570 | 7.55 | 188.47 |
| AVX2 | 144.79 | 137.78–163.85 | +24.03% | 2.072 | 5.87 | 187.97 |
| AVX-512BW | 133.64 | 121.62–157.97 | +14.48% | 2.245 | 6.14 | 189.48 |

Both SIMD methods beat scalar in all seven matched passes. AVX2 beat
AVX-512 in five. The SIMD ranges overlap. The automatic preference for
AVX2 is provisional pending a comparable local run on the Ryzen 7 7700X.

| Single-core transformation, Mbp/s | Phase 3 | AVX2 | AVX-512BW |
|---|---:|---:|---:|
| 150 bp, no counts | 143.49 | 12,305.35 | 12,940.65 |
| 1,048,579 bp, known and GC counts | 136.50 | 14,766.64 | 30,426.11 |

The isolated medians include repeated use of in-memory inputs, an output
buffer and a small checksum. There is no FASTQ writer in this timing.
AVX-512 was fastest here. That ranking did not hold for full WGS on the VM.

- All 24 runs passed the audit and generated identical R1 and R2 hashes
  within each seed. All 60 replay cases passed for single/bulk, paired and
  unpaired, 1/4/8 CPUs, mixed orientations, artifacts, indels and compression.
- All three explicit methods passed unit tests and integration checks for
  simulation modes, mutation replay, release safety and INDUCE-seq.
- Dedicated tests passed with AddressSanitizer and UndefinedBehaviorSanitizer.
  LeakSanitizer could not run under the host tracer and was disabled for that
  check. Separate builds with AVX-512 disabled and with scalar-only reverse
  complementation selected AVX2 and scalar automatically, respectively.
- Inspected the linked GCC code for the AVX2 kernels. No AVX-512 mask or
  EVEX instructions remained after restricting the native translation unit.
- A clean worktree ran phase4.sh in smoke mode after the auto preference
  changed. The rebuilt phase 3 executable matched the timed control digest.
  This check repeated the 60 replay cases and verified the new auto selection.
  The explicit implementations did not change. Smoke timings are excluded.

[Trial data](results/phase4-trials.csv) · [Summary](results/phase4-summary.csv) ·
[Isolated timings](results/phase4-micro.csv) · [Metadata](results/phase4-experiment.json)

## Phase 5 · Bulk MT19937 and SIMD base-call errors

User-reported Ryzen 7 7700X phase 4 throughput was 416.76 Mbp/s scalar,
501.83 AVX2 (+20.41%) and 497.50 AVX-512 (+19.37%). The isolated 150 bp
results were 237.83, 18041.86 and 20684.98 Mbp/s respectively. Longer
sequences with counts reached 237.77, 26288.00 and 49570.29 Mbp/s.

- Generate 624 MT19937 words per block with a separate vectorizable
  tempering pass. Keep existing seed sequences and read-job boundaries.
  Standard initial and coordinating draws and mutation RNG are unchanged.
- Compare scalar distribution calls on the bulk engine, then vectorized
  lookahead over 8 or 16 bases. Consume only definite misses. At the first
  ambiguous base or possible substitution, resume exact scalar sampling.
  Preserve rejection draws, quality updates and short read lengths.
- Pin the actual phase 4 executable. Fix AVX2 quality and reverse
  complementation for every phase 5 comparison and retain previous stage
  experiments with scalar error simulation.

### Phase 5 tests and reproducibility

- Add an independent standard-engine oracle, explicit tests around the strict
  probability boundary, refill and reseed tests, all 80 supported Q scores,
  every MT position and comparison of the next raw words after each read.
- Add phase5.sh for automatic pinned builds, matched replay, end-to-end
  simulation and isolated timing of MT words and the error loop.

### Phase 5 measurements · 2026-12-20

AMD EPYC 9V74 VM, eight logical CPUs, GCC 14.2, native LTO. RadiSeq-Bench
quick profile with a 30 Mb synthetic reference, 10×, 1,000,000 pairs of
150 bp reads, HiSeq2500_v150, plain FASTQ and 96 MiB segment budget.
Each configuration ran once for warmup, then seven times with matched seeds
and shuffled order. The timer includes FASTQ output. Audits and hashing
ran outside the timer. All percentages compare medians.

| Configuration | Mbp/s | Min–max | vs phase 4 | vs bulk | Wall s | CPU s | Median peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Phase 4 (26eae29) | 147.88 | 135.55–162.99 | — | — | 2.029 | 5.835 | 188.1 |
| Bulk, scalar errors | 152.50 | 126.51–174.75 | +3.13% | — | 1.967 | 5.140 | 187.6 |
| Bulk + AVX2 | 165.34 | 147.40–186.02 | +11.81% | +8.42% | 1.814 | 4.614 | 188.3 |
| Bulk + AVX-512 | 154.85 | 135.84–173.38 | +4.71% | +1.54% | 1.937 | 4.631 | 187.7 |

Bulk beat the control in 5 of 7 matched rounds. AVX2 won 6 of 7 against
phase 4, 5 of 7 against bulk and 6 of 7 against AVX-512. AVX-512 beat
bulk in 3 of 7 rounds. The ranges overlap and VM timing varied widely.
Auto prefers AVX2 where supported and otherwise uses bulk with scalar
errors. Verify the ranking on the 7700X using the standard profile.

| Single-core workload | Standard scalar | Bulk scalar | Bulk + AVX2 | Bulk + AVX-512 |
|---|---:|---:|---:|---:|
| MT19937 million 32-bit words/s | 433.20 | 1,284.43 | — | — |
| Base-call loop, Mbp/s | 190.14 | 433.07 | 916.50 | 932.15 |

Each microbenchmark used one warmup and seven timed repetitions per
method. The word test sums 33,554,432 draws. The error test processes
200,000 in-memory reads of length 150 with fixed Q16, Q28 and Q37 positions.
It includes sequence reset and a checksum, and excludes quality sampling
and FASTQ output. AVX-512 led this isolated loop. AVX2 led full simulation.

### Phase 5 validation

- Matched 4,194,304 MT19937 words across 128 seeds. Bulk, AVX2 and AVX-512
  each passed 6,912 sequence, quality and stream-position cases plus
  strict-boundary tests. Isolated checksums matched within each workload.
- All 72 simulations in replay matched the phase 4 outputs. All 32 quick
  runs passed the audit with one million pairs each and identical SHA-256
  hashes for both mates within each seed, including warmups.
- Portable and native LTO unit tests passed. Scalar, bulk, AVX2 and AVX-512
  passed simulation modes, mutation replay, release safety and INDUCE-seq
  integration tests. Auto selected AVX2 with AVX-512 disabled and bulk with
  both explicit SIMD paths disabled.
- The base-call tests passed AddressSanitizer and UndefinedBehaviorSanitizer.
  Leak detection was disabled because the host tracer prevents LeakSanitizer.
- A clean worktree reproduced both executable hashes and passed phase5.sh
  with the smoke profile. Smoke results are excluded from the tables.

[Trial data](results/phase5-trials.csv) · [Summary](results/phase5-summary.csv) ·
[Isolated timings](results/phase5-micro.csv) · [Metadata](results/phase5-experiment.json)

## Phase 6 · Profile-guided reference loading and quality sampling

### Ryzen 7 7700X phase 5 results reported by the user

| End-to-end configuration | Median Mbp/s | vs phase 4 |
|---|---:|---:|
| Phase 4 | 493.50 | — |
| Bulk RNG | 551.30 | +11.71% |
| Bulk + AVX2 | 549.84 | +11.42% |
| Bulk + AVX-512 | 557.65 | +13.00% |

Isolated standard and bulk engines reached 690.64 and 2,249.27 million
words/s. The scalar, bulk, AVX2 and AVX-512 error loops reached 210.49,
543.89, 1,226.39 and 1,222.87 Mbp/s. These are distinct from WGS rates.

### 6a · Reference loading

- Cache byte classification and case conversion for the C locale. Fold
  uppercasing into mapped FASTA extraction when building genome templates.
  Other callers retain case. Preserve validation, hashing and record order.

### 6b · Direct quality draws

- Select the bulk engine once per AVX2 quality vector. Size the output once
  and sample directly into it. Keep the same standard-library distribution,
  inclusive ticket range, rejection draws and threshold comparison.

### 6c · Indexed quality CDF

- Add an indexed sampler with 153 four-byte entries per cycle. High ticket
  bits select an entry and the low 16 bits resolve a boundary. Use the
  original CDF for crowded intervals. This preserves the draw-to-score map.

### 6d · Fixed-range quality tickets

- Specialize unbiased multiply-high downscaling for bulk quality draws on
  compatible libstdc++ builds. A probe checks endpoints, rejections and
  a nontrivial ticket. Unsupported builds and standard engines retain
  std::uniform_int_distribution. Use RADISEQ_STD_QUALITY_DRAWS at compile
  time to exercise that fallback. Auto now requests indexed quality.

### Phase 6 measurements · 2026-12-20

AMD EPYC 9V74 VM, 8 logical CPUs, GCC 14.2 native LTO. The quick profile
uses a 30 Mb synthetic reference at 10×, 1,000,000 PE150 pairs,
HiSeq2500_v150, 96 MiB segment budget and uncompressed FASTQ. Both
reverse complementation and base-call errors used AVX2 throughout.
One warmup per build, then seven shuffled rounds with matched seeds.
Each rate counts both mates over process wall time. Percentages compare
medians. Wins use the preceding build and the same seed.

| Stage | Median Mbp/s | Min–max | Step | vs phase 5 | Wins | Wall s | CPU s | Median peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Phase 5 | 164.92 | 148.83–195.84 | — | — | — | 1.819 | 4.810 | 187.9 |
| Load | 170.25 | 154.10–206.73 | +3.23% | +3.23% | 5/7 | 1.762 | 4.813 | 187.0 |
| Direct | 196.70 | 157.33–217.86 | +15.54% | +19.27% | 4/7 | 1.525 | 4.259 | 188.0 |
| Buckets | 203.66 | 160.87–246.33 | +3.54% | +23.49% | 3/7 | 1.473 | 4.102 | 185.3 |
| Tickets | 207.17 | 181.33–242.40 | +1.73% | +25.62% | 4/7 | 1.448 | 3.774 | 184.0 |

The final build beat phase 5 in all seven matched rounds. Individual
steps were noisy. In particular, the indexed table alone won only three
rounds over direct AVX2. The combined indexed and fixed-range build
beat direct AVX2 in five rounds. Keep AVX2 explicitly selectable.
A matched 7700X run is needed to determine the ranking there.

| Single-core quality draws, millions/s | Phase 5 | Direct | Buckets | Tickets |
|---|---:|---:|---:|---:|
| R1 | 152.46 | 175.47 | 194.69 | 305.84 |
| R2 | 158.84 | 187.09 | 201.96 | 317.51 |

These medians include a per-score checksum. Every 30-million-draw trial
matched its mate-specific checksum and subsequent RNG word. Load uses
the same sampler as phase 5 and was omitted from this isolated test.

### What the profile showed

The initial eight-CPU profile attributed 280 of 521 executable samples
to quality filling and worker integer draws together. Character
classification and case conversion were visible in libc. That motivated
the four changes above. A separate matched check on the warmup seed
produced the following flat SIGPROF counts with the included profiler.

| Symbol or group | Phase 5 | Tickets |
|---|---:|---:|
| All samples, including shared libraries | 785 | 621 |
| In the RadiSeq executable | 571 | 488 |
| Quality fill including inlined work | 211 | 212 |
| Standalone uniform integer distribution | 95 | 5 |
| AVX2 base-call screening | 100 | 92 |
| MT19937 refill | 45 | 44 |
| libc isspace, isalpha and toupper | 80 | 0 |

Quality filling (43.4%), AVX2 error screening (18.9%) and generator refill
(9.0%) remain the largest named regions within the final executable.
Integer distribution samples can include non-quality callers. Inlining,
signal delivery across threads and VM scheduling affect attribution.
Use these samples to prioritize further profiling. They do not quantify
wall time spent waiting for work or writing to disk.

### Phase 6 validation

- All 40 timed and warmup runs passed output audits and produced identical
  R1 and R2 hashes within each seed. Both additional profile runs matched
  warmup hashes. The timing tables exclude profiling.
- All 60 replay runs with AVX2 errors passed. Repeating those 60 runs with
  AVX-512 errors also passed. This covers paired and unpaired, single
  and bulk, gzip, artifacts, indels and three thread budgets.
- Tested 14 quality profiles, 1,568 real cycles and 83 custom cycles.
  Checked CDF boundaries, bucket edges, score vectors and the next MT
  word against the standard engine. Tested all 256 byte classifications.
- Five builds agreed on FASTQ bytes and reference identity for mixed case
  and whitespace. All rejected invalid symbols, an empty record, a duplicate
  ID, sequence before a header and a non-ASCII sequence byte.
- Default and native LTO tests passed. Every new stage passed simulation
  modes, mutation replay, release safety and INDUCE-seq tests.
- Dedicated tests passed with AddressSanitizer and UndefinedBehaviorSanitizer
  with leak checking disabled under the host tracer. A separate build
  disabled both AVX2 quality sampling and specialized ticket generation.
- A clean checkout ran phase6.sh with the smoke workload and reproduced
  the five executable hashes. The smoke timings are excluded.

[Trial data](results/phase6-trials.csv) · [Summary](results/phase6-summary.csv) ·
[Quality timings](results/phase6-micro.csv) · [Profile](results/phase6-profile.csv) ·
[Metadata](results/phase6-experiment.json) · [Runner guide](README.md)

### Phase 6 follow-up · Ryzen 7 7700X, 16 logical CPUs

The user reported the following matched standard PE150 medians with AVX-512
error checks. The isolated tests use a single bulk engine. The load stage
kept phase 5 quality code.

| Build | End to end, Mbp/s | vs phase 5 | R1, million draws/s | R2, million draws/s |
|---|---:|---:|---:|---:|
| phase5 | 552.55 | — | 224.74 | 223.78 |
| load | 637.38 | +15.35% | — | — |
| direct | 664.39 | +20.24% | 314.54 | 314.60 |
| buckets | 664.03 | +20.18% | 296.77 | 301.99 |
| tickets | 669.60 | +21.18% | 489.36 | 504.35 |

The biggest measured step was reference loading (+84.83 Mbp/s).
From direct to tickets, quality throughput rose 55.58% and 60.31% for
the two mates, with a 0.78% increase in median WGS throughput. The raw
per-trial wall times were not supplied, so the smaller differences may
reflect run-to-run variation.

[User-supplied flat profile](results/phase6-7700x-profile.csv), shell prompt
removed. Both profile runs matched the expected FASTQ digests.

| Region | Phase 5 samples | Tickets samples | % of all tickets samples |
|---|---:|---:|---:|
| Quality fill including inlined work | 2,184 | 1,698 | 29.09% |
| Unresolved libc | 1,488 | 1,679 | 28.76% |
| AVX-512 base-call screening | 702 | 826 | 14.15% |
| MT refill | 250 | 270 | 4.62% |
| Mapped FASTA extraction, identity and layout | 244 | 333 | 5.70% |
| FASTQ record assembly | 69 | 90 | 1.54% |
| Total, including libraries | 7,614 | 5,838 | 100% |

The top two named RadiSeq functions account for 2,524 of 3,792 executable
samples (66.56%) or 43.23% of all samples. The profile cannot resolve
the unnamed libc activity or distinguish a blocked writer from a starved
worker. The three named character classifications fell from 702 samples
to zero. Function inlining and different sample totals limit comparisons.

Added a disposable timing build to measure serial setup, pipeline work
and queue waits against the existing FASTQ hashes. The simulator and
its defaults are unchanged. See the runner guide for interpretation.

The diagnostic passed a quick-profile run on the eight-CPU EPYC host
with exact R1 and R2 matches for warmup and three measured seeds.
A separate negative control with a deliberately incorrect R1 digest
failed as expected. Ryzen elapsed intervals have not been measured here.

### Phase 6 FASTQ timing follow-up · Ryzen 7 7700X

User-reported diagnostic on the 16-CPU standard workload. Warmup 3.523 s,
then 4.422, 4.372 and 4.275 s. All four runs matched both FASTQ digests.
The 4.372 s median corresponds to 548.95 Mbp/s over 2,400 million bases.
Keep this separate from the 669.60 Mbp/s uninstrumented median. The
environments and I/O state at the two measurement times can differ.

| Interval | Median ms | Scope |
|---|---:|---|
| Layout | 88.3 | Before bulk |
| Identity | 185.6 | Before bulk |
| Template and index | 381.7 | Before bulk |
| Bulk | 3,596.6 | Includes setup, pipeline and close |
| Engine setup | 0.5 | Inside bulk |
| Pipeline | 1,745.6 | Concurrent |
| Writer close | 1,755.2 | After pipeline, before commit |
| Worker generation | 1,462.9 | Per-worker mean within pipeline |
| Worker pop / push | 265.5 / 0.2 | Per-worker mean within pipeline |
| Writer write / pop | 1,702.5 / 30.7 | Within pipeline |
| Dispatcher credit wait | 1,719.1 | Within pipeline |

The writer spent 97.4% of the pipeline interval in paired writes. The
subsequent close span was about 40% of wall time by ratio of medians.
It combines two stream closes, exclusive links and removals of partial
names. It excludes the final transaction fsync calls. Credit waits overlap
other work and cannot be added to write or generation times.

The revised diagnostic measures these operations separately and includes
an opt-in comparison of 32 MiB writeback requests during generation.
Both modes synchronize staged outputs and directories as before. No
production behavior changed. See the runner guide for the exact command.

### Writeback experiment · EPYC VM, quick profile

Same eight logical CPUs, AVX2 errors, indexed quality and uncompressed
PE150 as the earlier quick profile. Each mate had ten complete 32 MiB
ranges. One excluded warmup and seven timed seeds per method, alternating
order. All 16 runs matched both recorded hashes, bytes and request counts.

| Median | Plain | Earlier writeback |
|---|---:|---:|
| Wall, ms | 1,383.91 | 1,348.96 |
| Throughput, Mbp/s | 216.78 | 222.39 |
| Writer calls during pipeline, ms | 394.48 | 684.64 |
| Writer close, ms | 66.90 | 0.69 |
| Transaction commit, ms | 154.38 | 14.25 |
| FASTQ sync within commit, ms | 0.83 | 0.64 |

Writeback won five of seven rounds (+2.59% by throughput medians).
A preliminary run using the older subprocess timer gave +10.41% with
four wins in seven rounds. The table uses the same wait4 timer as the
benchmark suite. Results varied substantially. A smaller close interval
alone does not justify enabling this by default. The 7700X writeback
comparison remains unmeasured.

[Matched diagnostic runs](results/phase6-writeback-quick.csv)

### Ryzen 7 7700X · 32 MiB writeback decision

The user ran the instrumented phase 6 comparison on the standard workload.
All 12 runs matched both expected FASTQ hashes. Warmups were 3.556 s for
writeback and 4.546 s for plain and are excluded. Times below use the
reported per-round precision.

| Round | Plain s | Writeback s | Saved ms |
|---|---:|---:|---:|
| 1 | 4.127 | 4.327 | −200 |
| 2 | 4.173 | 3.970 | 203 |
| 3 | 4.412 | 4.326 | 86 |
| 4 | 4.509 | 4.371 | 138 |
| 5 | 4.490 | 4.337 | 153 |

| Median | Plain | Writeback |
|---|---:|---:|
| Wall ms | 4,412.110 | 4,326.703 |
| Throughput Mbp/s | 543.96 | 554.69 |
| Pipeline ms | 1,766.114 | 3,562.161 |
| Worker generation ms | 1,470.868 | 1,339.961 |
| Worker input queue ms | 273.795 | 2,178.300 |
| Writer calls ms | 1,679.953 | 3,546.161 |
| R1 / R2 writeback calls ms | 0 / 0 | 293.555 / 1,930.825 |
| Writer close ms | 1,855.384 | 2.163 |
| R1 / R2 close ms | 945.092 / 910.227 | 1.054 / 1.038 |
| Commit ms | 58.408 | 52.806 |
| FASTQ sync within commit ms | 0.130 | 0.127 |

Writeback won four of five rounds (+1.97% by median throughput).
The difference of median wall times was 85.407 ms. Mean paired savings
were about 76 ms using the rounded trials. The 1,853 ms drop in close
time coincided with a 1,796 ms increase in pipeline time. The hint calls
ran on the only writer. Worker input waits rose by about 1.9 s per
worker. These intervals overlap. Medians need not add. Link and unlink
calls were below 0.03 ms each by median. The data do not identify why
R2 took longer or establish an underlying device limit.

Keep production output unchanged. This small instrumented comparison does
not establish a repeatable benefit, and no earlier production throughput
should be scaled by its percentage. Add --head-to-head to fast_five.py
for fresh, uninstrumented RadiSeq and NGSNGS comparisons. Launcher tests
verified the selection, temporary configuration and round order. NGSNGS
was unavailable on the development VM, so no new cross-tool speed is claimed.

### Phase 6 head-to-head · Ryzen 7 7700X, 16 logical CPUs

User-reported standard benchmark with six measured rounds, alternating
which tool ran first. Warmups (774.20 Mbp/s for RadiSeq and 705.94 for
NGSNGS) are excluded from the summaries. Both tools emitted 8,000,000
pairs of 150 bp reads in every trial from a 120 Mb synthetic reference
at 20× with uncompressed FASTQ.

| Tool and model | Median Mbp/s | Range | Median wall s | Median peak RSS MiB |
|---|---:|---:|---:|---:|
| RadiSeq dev, HiSeq2500 v150 | 686.96 | 670.44–696.65 | 3.494 | 707.1 |
| NGSNGS, L150 empirical | 678.85 | 660.33–712.57 | 3.535 | 1,037.0 |

RadiSeq had the higher sample median by 8.11 Mbp/s (+1.19%). Each tool
won three rounds. The mean within-round difference was +1.51 Mbp/s
for RadiSeq, with a sample standard deviation of 21.90 Mbp/s. This run
does not establish a consistent speed advantage. The median peak RSS
was 329.9 MiB lower for RadiSeq (31.8%). Linux wait4 reports a high-water
mark, not a sum over child processes.

The error models differ. Equal pair counts alone do not establish matched
read fidelity, output byte counts or storage durability. The pasted report
did not include quality.csv or per-run RSS. Preserve those and the original
experiment metadata alongside any publication results.

[Reported trial rates](results/phase6-7700x-paired.csv) include round zero
for provenance. Regenerate the paired figure from the repository root
with `python3 tools/performance/plot_7700x.py` using Matplotlib.

## Phase 7a — shared reference scan

Standalone layout and identity now share one streaming FASTA metadata and
raw SHA-256 pass. Keep both identifier checks, all copy orders and the
independent SDD length checks. The path API remains available for INDUCE.

## Phase 7b — FASTA letter runs

Count uninterrupted ASCII-letter spans with a vectorizable reduction.
Use the original scalar checks for mixed whitespace, malformed data and
headers. Limit each attempt to one line or the current 1 MiB input block.

## Phase 7c — mapped strand construction

Write normalized sequence and counted reverse complement into bounded,
non-overlapping final spans. Remove batch strings and the full scratch fill.
Keep the preallocation, post-build checks, read-only protection, strand naming
and GC weighting. The private unused tail now starts with NUL.

### Template review

The final template candidate reuses both validated strands and their counts
for the second diploid copy in paired and grouped order. Reject an embedded
NUL in a FASTA header before normalization, as the old mapped reader did.

### Phase 7 measurements and validation

The following run used the shared AMD EPYC 9V74 host with 8 logical CPUs,
GCC 14.2, native LTO, indexed quality, AVX2 reverse complement, AVX-512
base calls and a 96 MiB segment budget. The quick profile used 30 Mb at
10× and one million PE150 pairs (300 Mbp) per trial. Each build had one
excluded warmup and five timed, seed-matched runs in shuffled order.

| Cumulative build | Median Mbp/s | Range | Median wall ms | Startup ms | Peak RSS MiB¹ | Wins vs phase 6 |
|---|---:|---:|---:|---:|---:|---:|
| phase6 · e178839 | 224.90 | 201.19–251.92 | 1333.95 | 228.45 | 187.2 | — |
| scan · 4867166 | 201.81 | 177.70–278.67 | 1486.56 | 168.95 | 185.4 | 2/5 |
| fast · c5c78c0 | 252.70 | 178.86–264.80 | 1187.18 | 152.83 | 185.6 | 4/5 |
| template · cb12cc6 | 283.50 | 178.66–286.47 | 1058.22 | 59.72 | 114.8 | 3/5 |

¹ Median per-process peak RSS. Startup covers launch to the flushed layout
validation message in separate short runs on the same FASTA. It includes
configuration and storage checks.

The median throughput difference was +26.06% for the final build. The
shared host showed substantial timing variation. The scan alone reduced
startup while its full-run median fell 10.27%. The final build lost rounds
one and four. Its launch-to-validation range was 57.29–67.27 ms compared
with 212.48–259.33 ms for phase 6. Peak RSS fell about 39%. The original
scratch reservation remains in place. The reduction comes from how much
of the mapping is touched and how many intermediate copies are needed.

The earlier prototype at 6adcaae measured 217.16 vs 186.51 Mbp/s with
the same quick settings. That preliminary run preceded diploid span reuse
and the header NUL check. All tables and linked CSVs here use the clean
four-build rerun. The two runs have different baselines.

- All 24 full and 24 startup trials agreed on reference identity and both
  FASTQ hashes within each seed and workload. Full trials had the requested
  pair counts and matching quality, GC and byte counts.
- Replay passed all 48 combinations of build, mode and thread budget.
  Four valid and ten malformed reference cases passed for every build.
- Simulation modes, mutation replay, release safety and INDUCE integration
  passed for all four builds. The C++ tests check exact forward and reverse
  strings, strand labels, GC weights, both copy orders, unpaired suffixes,
  exact capacity, one-byte-short failure and guard bytes.

The standard Ryzen 7 7700X run is still required. Compared with the earlier
3.494 s median, 800 and 1,000 Mbp/s need savings of 494 and 1,094 ms
respectively. A smaller workload on another CPU cannot establish either rate.

[Full trials](results/phase7-trials.csv) · [Summary](results/phase7-summary.csv) ·
[Startup trials](results/phase7-reference.csv)

### Phase 7 · Ryzen 7 7700X, 16 logical CPUs

User-reported standard run `phase7-20261220-205425`. 120 Mb at 20×,
2,400 Mbp per trial. One warmup per build excluded. The runner confirmed
matched FASTQs and reference identities. [Trial rates](results/phase7-7700x-trials.csv)
are transcribed to the precision displayed by the runner.

| Stage | Median Mbp/s | Wall ms | Separate startup ms | Peak RSS MiB | Wins vs phase 6 |
|---|---:|---:|---:|---:|---:|
| phase6 | 683.32 | 3512.24 | 670.16 | 707.2 | — |
| scan | 705.50 | 3401.86 | 574.48 | 706.4 | 3/5 |
| fast | 706.00 | 3399.46 | 460.50 | 706.2 | 4/5 |
| template | 805.27 | 2980.36 | 194.13 | 415.8 | 5/5 |

The final build gained 17.85% in median throughput and cleared 800 Mbp/s
in three of five rounds. At this workload 1,000 Mbp/s requires another
580.36 ms off the median. Even eliminating the entire measured startup
would leave substantial time to save during sequencing and output.

## Phase 8 · SIMD indexed quality sampling

Add explicit `simd256` and `simd512` samplers. They process 8 or 16 consecutive
cycles with packed indexed CDF entries. Each group peeks at the existing
bulk MT19937 stream. A rejection or refill boundary replays that group in
order. Dense buckets use the original CDF and tails use indexed draws.
The legacy `avx2` threshold search and the automatic indexed default remain
available. Explicit unsupported SIMD requests fail before simulation.

### Phase 8 measurements · shared AMD EPYC 9V74 host

The quick run used GCC 14.2 native LTO, 8 logical CPUs, a 96 MiB segment
budget, 30 Mb at 10×, one million PE150 pairs and plain FASTQ. AVX2 reverse
complement and AVX-512 base calls were fixed. One warmup per configuration
preceded six timed rounds with all six orders represented. The baseline
was phase 7 at `ae53f0d`. Both SIMD configurations used `f49b6f0`.

| Sampler | Median Mbp/s | Range | vs phase 7 | Median wall ms | Median paired ms saved | Wins vs phase 7 | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| phase7 | 256.46 | 175.16–268.92 | — | 1169.87 | — | — | 113.8 |
| simd256 | 284.66 | 202.80–376.64 | +11.00% | 1054.01 | 181.74 | 5/6 | 115.3 |
| simd512 | 283.17 | 226.14–312.91 | +10.41% | 1059.86 | 139.13 | 6/6 | 113.9 |

Paired savings are medians of same-seed wall differences. Throughput
and wall time are each summarized independently. Peak RSS is the median
of the per-run Linux high-water marks.

| Sampler | R1 million quality draws/s | R2 million quality draws/s |
|---|---:|---:|
| phase7 | 318.19 | 334.30 |
| simd256 | 403.57 | 449.46 |
| simd512 | 438.29 | 468.77 |

The quality benchmark ran on one CPU and included the rolling checksum.
All 42 invocations agreed on the checksum for their mate and the next
generator word. All 21 end-to-end trials matched by seed on both FASTQ
digests, output bytes, pair count, quality and GC summaries. The reference
identity and configured methods were checked in each manifest.

The two SIMD paths split their head-to-head rounds 3–3. The 0.5% median
difference is small relative to the observed timing range. Keep automatic
selection on indexed pending standard runs on the target processor.

### Phase 8 validation

- The standard C++ engine and integer CDF served as the oracle across
  14 profiles, 1,568 cycles and 83 custom cycles. Additional fixtures
  exercised dense buckets, inclusive boundaries, every rejection lane,
  partial vectors, refill boundaries and the next engine word.
- Exact replay passed for all three configurations at three thread
  budgets across four read modes. Each SIMD option passed the simulation
  mode, mutation replay, release safety and INDUCE integration suites.
- AVX-512-disabled, SIMD-disabled and forced standard-ticket test builds
  passed. AddressSanitizer and UndefinedBehaviorSanitizer passed with
  leak detection disabled because LeakSanitizer failed under process tracing.

[End-to-end trials](results/phase8-trials.csv) ·
[Summary](results/phase8-summary.csv) ·
[Quality draws](results/phase8-micro.csv)

### Phase 8 · Ryzen 7 7700X, 16 logical CPUs

User-reported standard run `phase8-20261220-211254`. 120 Mb at 20×,
8 million PE150 pairs. Six balanced rounds with one excluded warmup
per configuration. [Trial rates](results/phase8-7700x-trials.csv) retain
the displayed precision.

| Stage | Median Mbp/s | Wall ms | RSS MiB | R1 M/s | R2 M/s | Paired ms saved | Wins vs phase 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| phase7 | 848.23 | 2829.81 | 416.0 | 477.31 | 494.15 | — | — |
| simd256 | 831.65 | 2885.94 | 415.8 | 651.57 | 664.74 | −24.46 | 2/6 |
| simd512 | 847.21 | 2833.19 | 413.5 | 664.45 | 663.40 | −33.65 | 2/6 |

Quality draws per second improved by 34–39% on a single CPU. Neither
width produced a repeatable end-to-end gain. Keep indexed quality as
the default and use the phase 8 executable with indexed sampling as
the next baseline. Relative to 2829.81 ms, reaching 1,000 Mbp/s on this
workload would require saving 429.81 ms.

## Phase 9 · FASTQ output

### Reusable buffers

Replace per-job string allocation with one lazily filled pair of buffers
per in-flight credit. Write each complete record into a checked span.
Worker and writer queues carry slot IDs. Inline execution uses slot zero
and fused waves use distinct slots until their whole wave has drained.
The ordered writer can send a ready block without inserting it into a map.

### Paired output scheduling

The `buffer` mode writes and seals both mates serially. The
`finish` option overlaps stream closing on the coordinator and a free pool
worker. Both closes must succeed before publishing either mate. The
`split` option also overlaps R1 and R2 writes. The coordinator drains
a bounded FIFO in R1 order and returns each credit only after R2 succeeds.
No additional threads are created. Preserve staged output, exclusive link
publication, final synchronization and interruption checks.

### Phase 9 results · shared AMD EPYC 9V74 host

The quick profile generated 1 million PE150 pairs per trial on a 30 Mb
synthetic reference at 10×. GCC 14.2 native LTO, 8 logical CPUs, 96 MiB
segment memory, 4,096 fragments per job, plain FASTQ, indexed quality,
AVX2 reverse complement and AVX-512 base calls were fixed. The baseline
was `0545fb1`. All three experimental modes were selected explicitly on
the same candidate binary at `2941e06`. One warmup per configuration was
excluded. Eight measured rounds used two balanced four-round orders.

| Mode | Median Mbp/s | Range | vs phase 8 | Wall ms | Paired ms saved | Wins | CPU s | RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| phase8 | 273.27 | 214.85–340.45 | — | 1098.74 | — | — | 3.288 | 114.2 |
| buffer | 266.45 | 205.08–298.61 | −2.50% | 1126.57 | −65.54 | 1/8 | 3.351 | 111.7 |
| finish | 275.33 | 222.34–311.61 | +0.75% | 1091.53 | −42.40 | 3/8 | 3.214 | 112.3 |
| split | 287.88 | 240.41–370.42 | +5.34% | 1046.84 | +56.34 | 5/8 | 3.534 | 111.5 |

Paired savings are the median of baseline minus candidate wall time
within each round. The other columns summarize their own distributions.
The split writer showed the highest median throughput at increased CPU
cost. The ranges overlap and five wins in eight rounds provide limited
evidence. The serial buffer change alone slowed this workload. Storage
and filesystem behavior may change these rankings on the 7700X.

The performance branch now provisionally selects split for uncompressed
paired output with an explicit total budget of at least five. All other
cases use buffer by default. This selection was made after the sweep.
The runner continues to pin the exact binaries and explicit modes tested
above. The normal quality sampler remains indexed.

### Phase 9 validation

- All 36 runs matched on ordered reference identity and both FASTQ
  hashes per seed. The independent audit also checked CPU allocation,
  executable hashes, pair counts, quality summaries, GC, file bytes
  and the balance of each four-round schedule.
- All 48 combinations of build, mode and thread budget passed exact
  replay. All three output modes passed simulation mode, mutation
  replay, release safety and INDUCE integration checks.
- The packed-record test compared 256 blocks against independently
  assembled text, including empty and reused blocks, long identifiers
  and changing capacities. AddressSanitizer and UndefinedBehaviorSanitizer
  passed on this test with leak detection disabled.
- Stress checks exercised a single in-flight block, one-slot queues,
  fused scheduling, ordered and unordered mates, plain and gzip output.
  Per-process file limits forced plain write and gzip close failures.
  Each run aborted without a stale lock, staging directory, published
  FASTQ or completion manifest, and preserved an unrelated sentinel.
- The final default was checked against phase 8 at budgets 1, 4, 5, 8
  and 16, including gzip and single-end exceptions.

[Raw trials](results/phase9-trials.csv) · [Summary](results/phase9-summary.csv)

### Phase 9 · Ryzen 7 7700X, 16 logical CPUs

User-reported standard run `phase9-20261220-213029`, 120 Mb at 20×, eight
million PE150 pairs. Four balanced rounds after excluded warmups.
[Trial rates](results/phase9-7700x-trials.csv) retain the displayed precision.

| Mode | Median Mbp/s | Wall ms | CPU s | Peak RSS MiB | GB/s | Paired ms saved | Wins vs phase 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| phase8 | 829.28 | 2894.24 | 16.314 | 418.2 | 1.94 | — | — |
| buffer | 873.69 | 2747.12 | 17.723 | 369.2 | 2.04 | 144.63 | 4/4 |
| finish | 882.08 | 2720.86 | 17.834 | 369.4 | 2.06 | 173.37 | 3/4 |
| split | 846.84 | 2836.69 | 18.447 | 369.3 | 1.98 | 75.48 | 2/4 |

Finish beat split in three rounds and buffer in three. The median advantage
over buffer was small and the fourth finish versus buffer difference was
only 0.28 Mbp/s. Prefer finish for the plain paired path at explicit budgets
of five or more while keeping split selectable. A 2,400 Mbp trial needs
320.86 ms less wall time than the finish median to reach 1,000 Mbp/s.

## Phase 10 · GCC profile-guided optimization

The pinned runner builds a native LTO control and a native LTO build
optimized with GCC profile feedback from the same revision (`181f10f`).
The compiler learns execution counts from the existing simulator. The
read model, output format and random stream are unchanged. Both samplers
share the same profile and the same two final executables. The normal
build remains unprofiled, and `split` remains available explicitly.

Training used a different synthetic reference and seed (910731) from
the measured runs (424242 plus the round number). Both training runs
emitted 40,000 PE150 pairs on a 6 Mb reference at 2×. The instrumented
binary uses atomic updates. The runner checks for profiles for all
translation units and treats GCC missing-profile and coverage-mismatch
diagnostics as errors. It checks the profiles after replay to detect
accidental use of an instrumented binary. The final binaries, build logs
and training metadata are retained in the results directory.

### Phase 10 results · shared AMD EPYC 9V74 host

Quick profile, 30 Mb at 10×, 1 million PE150 pairs per trial, 8 logical
CPUs, GCC 14.2, 96 MiB segment memory, 4,096 fragments per job, plain
FASTQ with finish, AVX2 reverse complement and AVX-512 base calls.
Eight seed-matched rounds in two balanced groups of four. One warmup
per configuration, compilation and training excluded.

| Compiler and quality | Median Mbp/s | Range | vs control | Wall ms | CPU s | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| Native LTO, indexed | 274.22 | 215.62–330.02 | — | 1094.47 | 3.359 | 111.5 |
| PGO, indexed | 291.13 | 219.98–336.42 | +6.17% | 1030.52 | 3.103 | 111.3 |
| Native LTO, SIMD512 | 287.91 | 228.86–325.59 | +4.99% | 1042.00 | 3.130 | 111.4 |
| PGO, SIMD512 | 309.49 | 214.71–325.60 | +12.86% | 969.38 | 2.750 | 111.1 |

| Candidate vs comparison | Median paired ms saved | Wins |
|---|---:|---:|
| PGO vs LTO with indexed | 56.69 | 5/8 |
| PGO vs LTO with SIMD512 | 2.63 | 4/8 |
| SIMD512 vs indexed with PGO | 53.41 | 5/8 |
| PGO with SIMD512 vs LTO with indexed | 74.85 | 6/8 |

The combined configuration had the highest throughput median. The
12.86% gain includes a sampler change. Holding SIMD512 fixed, PGO won
only half of the rounds despite a 7.49% increase in the throughput
median. Paired savings measure the median within-round difference in
wall time. The wide ranges limit how confidently these numbers can be
applied to the 7700X. The target on the standard workload remains
2.400 s for 2,400 million bases.

### Validation

- The two instrumented runs matched on both FASTQ hashes. GCC recorded
  both runs in all 15 translation-unit profiles.
- Exact replay passed 48 combinations of build, sampler, read mode and
  thread budget. All configurations passed one-slot queue, fused,
  unordered, gzip, forced write failure and forced close failure tests.
- Both PGO sampler choices passed simulation modes, mutation replay,
  release safety and INDUCE integration tests.
- An independent audit verified all 36 benchmark trials including warmups.
  It checked executable and reference hashes, output mode, CPU allocation,
  balanced order, counts, quality summaries, mate hashes and FASTQ bytes.

[Trials](results/phase10-trials.csv) · [Summary](results/phase10-summary.csv)

### Phase 10 on Ryzen 7 7700X and follow-up comparison

Reported run `phase10-20261220-214529` used 16 CPUs, a 120 Mb synthetic
reference at 20× and eight million PE150 pairs per process. Each configuration
had one warmup followed by four timed rounds. The [trial rates](results/phase10-7700x-trials.csv)
are rounded console values. Wall and CPU medians below come from the original
summary. The median rate and median wall time are computed independently.

| Build and quality sampler | Mbp/s | Wall ms | CPU s | Peak RSS MiB | GB/s |
|---|---:|---:|---:|---:|---:|
| Native LTO, indexed | 838.07 | 2866.70 | 17.779 | 369.2 | 1.96 |
| PGO, indexed | 841.87 | 2850.93 | 16.117 | 369.0 | 1.97 |
| Native LTO, SIMD512 | 837.09 | 2867.10 | 15.325 | 369.1 | 1.96 |
| PGO, SIMD512 | 861.50 | 2788.91 | 13.986 | 369.0 | 2.02 |

PGO with SIMD512 won 3/4 rounds against the indexed LTO control, with
86.54 ms median paired savings and 21.3% less median CPU time. PGO alone
won 2/4 rounds at each fixed sampler. Keep the standard comparison on
native LTO with indexed quality and finish. The observed wall-time change
does not justify requiring a training step. Output backpressure is a
hypothesis to test with a current profile.

Added an optional 80× comparison on the same reference and balanced the
five-tool order for five timed rounds at one CPU limit. No simulator code
changed. Checked byte-identical reference and auxiliary inputs, all five
command configurations and a scaled 6 Mb 80× RadiSeq run including the
FASTQ audit. Full 7700X cross-tool results are pending.

## Phase 11 · Locate the sustained throughput loss

[Reported 7700X medians and ranges](results/phase11-7700x-five.csv)
cover the same 120 Mb reference, 16 logical CPUs and five timed rounds per
entry. Values are rounded from two console summaries and their trial CSV
aggregates. The raw trials and quality reports remain on the benchmark host.

| RadiSeq dev | 20× | 80× |
|---|---:|---:|
| End-to-end Mbp/s | 886.74 | 634.57 |
| Wall seconds | 2.707 | 15.128 |
| Aggregate CPU seconds | 17.713 | 57.668 |
| Mbp per CPU second | 135.50 | 166.47 |
| Mean logical CPUs used | 6.52 | 3.82 |
| FASTQ GB per second of wall time | 2.07 | 1.49 |

The 80× run took 4.300 seconds longer than four times the 20× wall median.
That difference describes scaling. It does not measure time blocked on I/O.
CPU efficiency increased 22.9% while mean CPU usage fell 41.4%. NGSNGS
finished 2.153 seconds sooner at 80× and emitted 23.56 GB. Different output
sizes, layouts, synchronization and error models limit comparisons.

Added a Linux diagnostic against 2108be1. The instrumented build samples
writer wall and thread CPU clocks, queue calls, worker generation, parallel
close, commit and FASTQ sync. It retains all output integrity checks and
compares both mate digests to an unmodified build at each depth. No
production code, scientific model, durability or default settings changed.

### Diagnostic validation

The smoke check at 6 Mb (2× and 8×) and the 36 Mb check at 20× and 80×
passed on an eight-CPU Linux test host. Both mate hashes matched per depth.
The 36 Mb run verified 2.4 and 9.6 million pairs per build. The FASTQ
audits, counts and window byte sums passed. Parser tests reject missing,
duplicated, noncontiguous and inconsistent trace data.

In the 36 Mb traced 80× run, early and late logical output rates were
1.13 and 0.41 GB/s. The write calls used 7.424 CPU seconds over 7.567
elapsed seconds. The unmodified process took 6.087 seconds versus 9.272
with tracing at 80×. The discrepancy and single observations make this
a workflow check only. The 120 Mb Ryzen trace is pending.

[Local check](results/phase11-quick-timing.csv) ·
[20× windows](results/phase11-quick-20x-windows.csv) ·
[80× windows](results/phase11-quick-80x-windows.csv)

### Phase 11 on Ryzen 7 7700X

Run `phase11-20261220-230034-659191`. Both mate hashes matched the
unmodified build at both depths. [Trace seconds](results/phase11-7700x-timing.csv)
are rounded console values. The differences were computed before rounding.

| Depth | Base s | Traced s | Mean CPUs base / trace | GB | Early / late GB/s in trace |
|---|---:|---:|---|---:|---|
| 20× | 2.862 | 3.006 | 6.10 / 5.74 | 5.62 | 3.42 / 2.62 |
| 80× | 15.664 | 12.855 | 3.65 / 4.72 | 22.50 | 3.92 / 1.67 |

At 80× the writer spent 10.056 s in write calls during 10.151 s of pipeline
time. The writer used 4.929 CPU seconds during those calls. The other
5.127 s include blocking and descheduling. The dispatcher spent 10.101 s
waiting for reusable slots. Workers spent 5.511 s on average waiting for
jobs, while the writer waited only 0.066 s for output blocks. These times
overlap. Closing both streams took a further 2.422 s. Commit took 0.050 s
and the FASTQ sync measurement rounded to zero.

Output was the limiting stage of this trace. The counters cannot identify
an SSD cache limit, OS writeback or a particular filesystem effect. The
traced 80× process finished 2.809 s sooner than the unmodified run. Use
repeated uninstrumented runs for speed comparisons.

## Phase 12 · Queue depth and ordered FASTQ writes

- Keep the phase 9 finish path as the default. Compare a deeper output
  queue using the unmodified binary against its automatic sizing.
- Add opt-in fd and batch modes for plain paired FASTQs at explicit CPU
  budgets of at least five. Both retain the original temporary descriptor.
  The first issues writev for one block per mate. The second submits up to
  12 existing blocks per mate, capped at half the available slots with a
  minimum of one. The writer releases slots after both mates succeed.
- Handle short writes, interrupted calls, empty vectors and zero progress.
  Preserve job seeds, ordering policy, close checks, synchronization and
  transactional publication. No changes to the scientific model.

### Local Phase 12 comparison

Eight logical CPUs on the AMD EPYC 9V74 test host, 30 Mb at 10×, one
million PE150 pairs per process. Four timed rounds follow a warmup for
each mode. This smaller run has only four generation workers, eight
automatic output slots, and four blocks per batch. On the 16-CPU Ryzen
run the automatic settings give 24 slots and up to 12 blocks per batch.

| Mode | Median Mbp/s | Range | vs control | RSS MiB | Median paired ms saved | Wins |
|---|---:|---|---:|---:|---:|---:|
| control | 269.41 | 238.31–344.35 | — | 109.5 | — | — |
| deep | 242.64 | 170.87–311.57 | −9.94% | 393.3 | −114.68 | 1/4 |
| fd | 300.29 | 189.30–335.97 | +11.46% | 112.4 | +46.91 | 2/4 |
| batch | 312.82 | 278.44–340.01 | +16.11% | 112.4 | +166.13 | 3/4 |

Grouping improved the median rate by 4.17% compared with fd and saved
110.52 ms in median same-seed differences (three wins). Wide ranges and
the smaller workload limit extrapolation. The 7700X sustained trial is
pending. Keep finish as the default.

- Rechecked counts, sampling, actual executable hashes, resolved parameters,
  reference identity, both FASTQ hashes and balanced order across all
  20 processes. The seed-matched quality and paired alignment summaries agree.
- Replay passed across Single and Bulk, paired and single-end, at one, four
  and eight CPUs. Small queues, group tails, unordered pairs, gzip, write
  limits and close failure rollback passed. The vector helper passed
  synthetic short writes, empty vectors, EINTR and error cases under ASan
  and UBSan with leak detection disabled.
- Both new paths passed the simulation mode, mutation replay and release
  safety integration suites.

[Local trials](results/phase12-trials.csv) · [Local summary](results/phase12-summary.csv)

### Phase 12 on Ryzen 7 7700X

Reported run `phase12-20261220-231450` used 16 logical CPUs, 120 Mb at 80×,
32 million PE150 pairs per trial, one warmup per configuration and four
timed rounds. [Per-trial rates](results/phase12-7700x-trials.csv) are rounded
console values. The table uses the reported full-precision aggregates
rounded by the benchmark, with warmups excluded.

| Mode | Mbp/s | vs control | Wall ms | CPU s | RSS MiB | GB/s | Paired ms saved | Wins |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| control | 653.00 | — | 14704.11 | 57.092 | 369.3 | 1.53 | — | — |
| deep | 669.32 | +2.50% | 14346.85 | 57.947 | 592.8 | 1.57 | +357.26 | 2/4 |
| fd | 674.34 | +3.27% | 14236.59 | 57.476 | 369.5 | 1.58 | +235.99 | 3/4 |
| batch | 651.58 | −0.22% | 14733.73 | 67.018 | 369.3 | 1.53 | +28.42 | 2/4 |

The fd candidate led on median rate and added 0.2 MiB of peak RSS. Its
median within-round rate gain was approximately 1.65%, calculated from the
rounded rates. Matched savings were about −55, +340, +132 and +1604 ms.
The 3.27% figure instead compares the median rates of the two builds.
Grouping lost to fd in three rounds with 526.80 ms median paired cost.
Deep used 223.5 MiB more peak RSS than control. Keep finish as the default
and fd as the candidate for confirmation. No simulator settings changed.

The read-only review checks matched trial summaries and reports how writer
CPU, off-CPU time and host dirty pages changed through each Phase 11 trace.
The detailed Ryzen window files remain on the benchmark host.

### Ryzen window review

The reported [time windows](results/phase11-7700x-windows-summary.csv)
for phase11-20261220-230034-659191 cover 16 groups of blocks at 20×
and 62 at 80×, summarized in four chronological parts per depth.
The review found ext4 for both result directories and matched both mate
digests across phases 11 and 12 for one shared reference, pair count
and seed. At 80× the first and last parts emitted 5.49 and 5.60 GB,
respectively. Writer CPU time went from 1.276 to 1.172 s while time off
CPU during writes rose from 0.051 to 2.161 s. The host dirty-page ratio
rose from 61.9% to 80.4% of the sampled threshold. Those measurements
are consistent with writeback pressure. They do not identify the device
limit or isolate descheduling from I/O waits.

## Phase 13 · Paired file completion and space reservation

A disposable build of 3036be6 measures per-mate close, pool dispatch delay,
FASTQ sync, full commit and block-device write counters. It compares
finish, fd and fd with space reserved at open. The last arm uses known
mate sizes from an earlier verified run as a diagnostic. No production
code or output guarantees changed.

### Local workflow check

The [8-CPU Linux run](results/phase13-quick-timing.csv) used the saved
Phase 12 quick profile (30 Mb, 10×, one million PE150 pairs, about 0.70 GB
per process). Each path occupied each position once over three seeds.
All nine runs reproduced the original paired SHA-256 values. A separate
three-way smoke run passed. The trace parser rejects missing reservations,
bad counts, invalid times, missing syncs and missing snapshots.

| Path | Median wall s | Concurrent close s | Commit s | Pipeline end through commit s |
|---|---:|---:|---:|---:|
| finish | 1.2167 | 0.0593 | 0.1430 | 0.1998 |
| fd | 1.0205 | 0.0001 | 0.2251 | 0.2268 |
| reserve | 1.1953 | 0.0002 | 0.2181 | 0.2201 |

Medians are computed independently. The fd path finished sooner than
finish for each seed. Reservation cost 47, 244 and 358 ms end to end
relative to fd. Almost the entire output appeared in device counters
after the pipeline on this small workload, unlike the sustained Ryzen
workload where the writer spent substantial time off CPU.

### Ryzen 7 7700X · Sustained 80× screen

[Reported measurements](results/phase13-7700x-timing.csv) from
phase13-20261220-235631-493245, using phase12-20261220-231450 on ext4.
Each arm ran once with 16 logical CPUs. Both mates matched the saved
digests in all three runs. The table follows execution order.

| Mode | Mbp/s | Wall s | Pipeline s | Close s | Commit s | Pipeline end through commit s |
|---|---:|---:|---:|---:|---:|---:|
| finish | 759.73 | 12.636 | 10.230 | 2.144 | 0.037 | 2.186 |
| fd | 646.35 | 14.853 | 12.268 | 0.0002 | 2.324 | 2.329 |
| reserve | 704.33 | 13.630 | 11.187 | <0.0001 | 2.180 | 2.185 |

The two finish closes overlap. With fd the two FASTQ sync calls in
commit took 2.271 s combined. Reserving space saved 1.223 s relative
to fd but still took 0.994 s longer than finish. Keep finish as the
control. A single pass in fixed order cannot establish relative speed.

The last-quarter logical and device rates agreed within 1% in every arm.
Device counters advanced by 3.56–3.76 GB between pipeline completion
and commit, including any unrelated traffic. This supports the writeback
explanation. For this output size, 800 Mbp/s requires writing about
22.50 GB in 12.00 s, an end-to-end average of 1.875 GB/s. The finish
trial missed by 0.636 s.

## Phase 14 · Timing through exit and through a common FASTQ sync

Added a matched two-tool diagnostic. It leaves the simulator and the
external suite unchanged. Each launch supplies two timings. The original
clock ends at process exit. The second ends after syncing both FASTQs and
their containing directory. The paired audit and file digests follow both
measurements. See the [runner instructions](README.md#phase-14--compare-process-exit-and-fastq-synchronization).

### Local workflow check

Linux ext4, AMD EPYC 9V74 virtual machine, eight logical CPUs. The quick
workload used a 30 Mb synthetic reference at 10× and one million PE150
pairs per process. The control binary reproduced the saved Phase 12 binary
digest. The local NGSNGS build used 3818c48f, HTSlib 1.22.1 with zlib and
htscodecs de42211c. Results are independent medians, with no warmup.

| Run | Tool | Exit Mbp/s | Synced Mbp/s | Extra ms | Wins at exit | Wins after sync |
|---|---|---:|---:|---:|---:|---:|
| [Four rounds](results/phase14-quick-trials.csv) | RadiSeq | 202.29 | 202.05 | 1.76 | 0/4 | 3/4 |
| Four rounds | NGSNGS | 225.02 | 193.25 | 219.23 | 4/4 | 1/4 |
| [Two-round repeat](results/phase14-quick-repeat-trials.csv) | RadiSeq | 183.05 | 182.84 | 2.06 | 1/2 | 1/2 |
| Two-round repeat | NGSNGS | 216.74 | 186.05 | 228.53 | 1/2 | 1/2 |

The repeat used the first two seeds again. Across both checks the extra
time ranged from 1.5 to 3.1 ms for RadiSeq and 216 to 236 ms for NGSNGS.
The timing rule affected the comparison. Which tool finished first varied
between runs. These timings cannot be extrapolated to the 7700X at 80×.
Both smoke checks and all 12 quick processes passed the FASTQ audit.
Every RadiSeq mate digest matched Phase 12. Tests cover timing boundaries,
missing and invalid mates, sync failures, replay mismatches and paired
summary accounting.

### Ryzen 7 7700X · Phase 14 sustained 80× on the 1 TB Samsung 970 EVO Plus

[Reported times](results/phase14-7700x-sustained.csv) from phase14-20261221-001423-149118.
The two rounds used opposite orders, 16 logical CPUs, 32 million PE150
pairs and no warmup. Both tools passed both audits. Both RadiSeq mate
hashes matched Phase 12 in each round. Times are rounded independently.

| Tool | Exit Mbp/s | Synced Mbp/s | Median extra s | FASTQ GB |
|---|---:|---:|---:|---:|
| RadiSeq | 703.64 | 703.30 | 0.0064 | 22.50 |
| NGSNGS | 632.62 | 548.12 | 2.3393 | 23.56 |

RadiSeq finished first in both rounds at both endpoints. Nearly all of
the extra NGSNGS time was spent in the two file sync calls. The previous
five-tool run gave a different exit ranking. Keep those results separate.
Models and output sizes differ, and the comparison has only two seeds.

Added an optional alternate filesystem for the Phase 14 workload. The
local two-tool smoke replay to a separate tmpfs passed both audits and
the saved RadiSeq hashes. This checked the runner only. The desktop
990 EVO has yet to be measured. No simulator changes.

### Ryzen 7 7700X · 20× RAM-backed comparison

[Reported head-to-head trials](results/phase14-7700x-tmpfs.csv) on 16 logical
CPUs used a 120 Mb synthetic reference, eight million PE150 pairs and plain
FASTQ in /dev/shm. RadiSeq reached 1,082.97 Mbp/s (1,054.69–1,099.44)
and NGSNGS reached 678.36 Mbp/s (652.01–704.56). RadiSeq led in all six
timed rounds. Exclude the warmup. These are process-exit timings for
different read models. They do not measure sustained SSD throughput.

## Phase 15 · Parallel gzip for FASTQ

Opt in with `RADISEQ_FASTQ_MODE=parallel-gzip` and `compress_output = True`.
Each existing read worker compresses its two mates independently after
releasing its segment reference. The writer consumes concatenated gzip
members using the existing slot credits, order policy and transactional
file publication. No additional threads, external compressor or RNG changes.
The one-worker fallback and default compressed mode use the original gzip
stream. The separate INDUCE-seq writer is unchanged.

### Local comparison

AMD EPYC 9V74 VM, eight logical CPUs, four read workers, native GCC LTO,
96 MiB segment budget, 4,096 fragments per job, level 3 for both gzip modes.
The quick profile generates one million synthetic PE150 pairs (30 Mb, 10×)
per process. One warmup per mode precedes three timed rounds with rotated
order. Measurements include close and commit, with checks outside the timer.
See the [trials](results/phase15-quick-trials.csv) and [medians](results/phase15-quick-summary.csv).

| Mode | Mbp/s | Wall s | CPU s | Peak RSS MiB | Output MB | Relative to serial gzip |
|---|---:|---:|---:|---:|---:|---:|
| Plain, finish | 162.52 | 1.846 | 3.83 | 110.6 | 700.17 | 8.80× |
| Serial gzip | 18.47 | 16.245 | 18.57 | 114.9 | 224.05 | 1.00× |
| Parallel gzip | 60.84 | 4.931 | 19.44 | 122.0 | 224.20 | 3.29× |

Parallel gzip beat serial gzip in all three rounds. It saved about 68% of
the plain bytes and produced about 0.07% more bytes than serial gzip.
Plain output was fastest here. Keep compression opt-in. Results on the
7700X and sustained 80× workload remain unmeasured.

All 12 quick processes matched both saved Phase 12 mate digests after
decoding. Plain mates passed the suite's FASTQ and orientation checks.
Level 0, 3 and 9 smoke comparisons passed. GNU gzip tested and decoded
both mates against the previous control. Regression tests cover single
and paired reads, multiple cells, fused queues, low budgets, one credit,
empty output, unordered delivery and failed writes. Audit tests reject
truncated gzip data, bad trailers and inconsistent matched trials.
