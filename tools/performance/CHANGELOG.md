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
