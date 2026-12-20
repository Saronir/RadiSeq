# RadiSeq — byte-bounded segment lifetime and bulk multinomial allocation

## Scope / upgrade base

Roadmap follow-up to the queue upgrade, queue hardening, integration package,
and **validation/performance** patch (GC/MDA regressions, working storage
preflight and contiguous quality CDFs). This is an incremental source patch;
no binary, reference genome, generated FASTQ, or caller output belongs in git.
The root Makefile and README were absent from the supplied live archive; they
are intentionally left untouched. New production helpers are header-only
except the footprint functions in the existing segment_context.cpp.

| # | Improvement | Status after this batch |
|---|---|---|
| 1 | Statistical GC-bias validation | Implemented (previous patch) |
| 2 | MDA distribution validation | Implemented (previous patch) |
| 3 | Disk-space estimation | Implemented (previous patch) |
| 4 | Contiguous quality CDF arrays | Implemented (previous patch) |
| 5 | Byte-budgeted segment queues | Implemented; lifetime bound, reporting, validation |
| 6 | Efficient bulk multinomial allocation | Implemented; cell-chunk distribution preserved |
| 7 | Total thread-budget management | Next |
| 8 | Immutable reference / mutation edit maps | Pending |
| 9 | Optional configuration GUI | Deferred |

## Detailed change log

| ID | Files | Before → after |
|---|---|---|
| MEM01 | `include/segment_byte_budget.h`, `source/sequencing.cpp` | A count-only queue bounded prepared segments but not all contexts retained by the dispatcher and jobs. New cancellation-aware byte credits attach to an aliasing shared owner; final context destruction releases the lease. Loader acquires credits before materializing the sequence or GC/MDA tables. Worker releases its reference before pushing a FASTQ block; dispatcher releases before waiting on the next segment, preventing a one-context-budget deadlock. Existing segment/work/output count and block credit limits remain independent. |
| MEM02 | `include/fasta_record_view.h`, `source/sequencing.cpp` | Previously built the full sequence by appending one base at a time even if unselected. Scan the mmap to count bases and identify record bounds without an owned chromosome string; skip zero-target records without materializing; selected unwrapped records use one contiguous copy, wrapped records allocate their final size and strip whitespace. Empty headers preserve record indices. |
| MEM03 | `segment_context.{h,cpp}` | Geometric GC-vector growth → exact pre-reservation for the known number of GC bins. Shared checked planner counts sequence and ID storage, both GC vectors, MDA primer sites and cumulative MDA weights, a fixed bookkeeping allowance; verify owned capacities fit the reservation before publishing. |
| CFG01 | `parameter_handler.{h,cpp}`, `NGSDefaultParameters.txt`, `summary_report.h`, `fileio.cpp` | New typed setting `segment_memory_budget_mib` and per-cell peak charge, live-context count, wait count, and zero-live-byte check. Run summary records configured budget plus maximum bytes/contexts and total waits across sequenced cells. |
| BULK01 | `include/bulk_allocation.h`, `source/sequencing.cpp` | Previously a random cell/chunk draw followed by one weighted CDF lookup and hash-map increment per fragment. Draw the same *law* for cell chunks, sum per-cell fragment totals, then sample each cell's multinomial by sequential conditional binomial draws. Skip all-zero cells and zero-mass records; use 64-bit counts, positive-weight suffix sums scaled by the maximum, exact residual for the final category and exact total checks. |
| BULK02 | `source/sequencing.cpp` | Check rounded read count before integer conversion; report allocation-stage seconds and fragment count. SE/PE coverage convention and intact pairs unchanged. |
| T01 | `tests/queue_allocation_models.h`, `tests/bulk_legacy_reference.h`, smoke driver and Python regressions | Added lifetime/cancel/overflow tests, parser equivalence, GC/MDA memory accounting, four-mode exact replay with positive/disabled budgets, cap rejection/partial output cleanup, cancellation during fragment failure, multinomial means/variances/covariance, original cell-chunk distribution comparison, zero/invalid weights, 5-billion-fragment allocation and fixed-seed replay. |
| B01 | `tests/bulk_allocation_benchmark.cpp`, `tests/pipeline_resource_benchmark.cpp`, `tests/benchmark_queue_allocation.py` | Reproducible benchmark kernels and identical before/after prepared-FASTA driver, explicit baseline/candidate binaries, Linux per-child peak RSS via wait4, interleaved repetitions, exact single-mode gzip hashes, read-count check and JSON output. |

## New configuration and resource semantics

```ini
# A strict admission limit for accounted segment storage, in binary MiB.
segment_memory_budget_mib = 512
# These prior settings are unchanged and remain useful:
segment_queue_capacity = 2
work_queue_capacity = 0
output_queue_capacity = 0
max_inflight_blocks = 0
fragments_per_job = 4096
```

- Allowed budget range: integer 0–1,048,576 MiB (converted with checked
  arithmetic). 512 MiB is a chosen default suitable as a starting point for
  normal human chromosome lengths and ordinary read lengths/GC bins, not
  a measured GRCh38 guarantee. 0 disables the limit while retaining
  lifetime accounting and the existing count bounds.
- Reservation includes owned sequence/ID storage (terminators and at least
  32 bytes per string), GC weights and GC cumulative weights, MDA primer
  locations and MDA cumulative weights, sizeof(SegmentContext) and 512
  bytes estimated bookkeeping per context. The planned quantities use the
  same GC-bin and MDA-primer count formulas as construction. The loader
  obtains the full reservation before creating those arrays or copying the
  sequence, and the builder reserves known vector sizes. Any unexpectedly
  larger actual container capacity is an explicit failure before publication.
- The limit bounds **charged context bytes**, not process RSS. File-backed
  mmap pages, allocator overhead/fragmentation, output/reorder blocks, zlib,
  thread stacks, metadata, SDD/MutaGen state and full mutated genome
  materialization are separate. This is not an OS-level memory quota.
- A single context above the limit is an explicit error, not a silent
  budget overshoot or deadlock. Increase the limit or disable it. A smaller
  context cap can reduce loader/worker overlap and increase elapsed time.
- The run log prints `Segment memory accounting: ... budget_bytes=...
  peak_charged_bytes=... peak_contexts=... waits=... live_bytes=0` per cell.
  A cap is enforced over all owning jobs, not just queued contexts.
- FASTQ data, order, and fixed-seed deterministic blocks are unchanged by
  the budget or parser under identical configuration and input. On failure
  existing cleanup behavior removes unfinished gzip handles; earlier
  completed cells may remain, so do not consume failed runs as complete.

For sizing, with sequence length S and GC bin size B, an enabled GC model
charges about S + 16 ceil(S/B) bytes (plus identifier/bookkeeping).
When MDA is enabled, add approximately (sizeof(long)+sizeof(double)) times
its actual primer count. For ordinary Linux 64-bit systems this is 16 bytes
per primer. The planner uses the precise counts and container capacity check.

## Bulk algorithm and scientific compatibility

We deliberately did **not** replace the cell-chunk distribution with a flat
multinomial over cells. The pre-existing random uniform eligible-cell choice
and random chunk length (at most max(1, total_fragments / nominal_cells))
are retained in law. Conditional on the resulting total N_c for a cell c,
the record counts have a multinomial law with normalized length/GC weights.

For each positive record i, let R be the remaining fragments,
W_i = sum of weights of records i through the last positive record.
Draw X_i ~ Binomial(R, w_i/W_i), decrement R by X_i, and give the final
positive record all R. Independent chunks with the same record
probabilities can be summed into this one per-cell multinomial. This
preserves conditional means, variances, covariances and the previous
cell-total overdispersion. Suffix sums avoid subtractive cancellation
and all assignments are in fragments (complete pairs in PE mode).

This replaces the old per-fragment loop (roughly O(F log K) plus hash
updates for F fragments and K records) with O(chunks + scanned records)
work plus binomial sampling, whose implementation cost depends on the
standard library. No claim of universal asymptotic constant-time binomial
sampling is made. Storage remains proportional to cells/records, not reads.

**Intentional incompatibility:** old bulk runs with the same seed can
produce different cell allocations and FASTQs because RNG draws are
reordered and replaced, despite the distribution being preserved. The
new allocator is reproducible for fixed seed/config/build and across worker
counts. Single-cell before/after gzip byte equivalence is checked. No
changes to mutation generation, R1/R2 pairing, coverage targets, quality,
MDA or GC probability formulas were intended.

## Measured results

Environment: Linux, GCC 14.2, C++17, -O2, pthread/OpenMP, zlib. Previous
validation/performance build is the baseline. Three interleaved repetitions
per condition; table values are medians. Benchmarks use prepared synthetic
FASTA (sequencer process only, not the full MutaGen/SDD pipeline).

### Memory and runtime: paired single-cell MDA sequencing

Eight unequal unwrapped records totaling 201,326,592 bases (192 MiB),
one cell, PE150, GC enabled, MDA enabled, 335,548 reads across both mates,
one ART worker, segment queue 8, two in-flight blocks, gzip level 1,
2,048 fragments/job. Cap chosen to admit the largest 32 MiB record plus
auxiliary storage but ordinarily prevent overlapping contexts.

| Engine / configuration | Peak RSS (MiB) | Peak charged context bytes (MiB) | Peak live contexts | Wall (s) |
|---|---:|---:|---:|---:|
| Previous count-only engine | 347.54 | not instrumented | not instrumented | 2.029 |
| New, unlimited | 339.48 | 121.80 | 5 | 2.083 |
| New, 37 MiB budget | 226.66 | 32.48 | 1 | 2.181 |

- **34.8% less peak RSS vs the previous engine**; 33.2% less vs the new
  unlimited engine. The charged context peak fell 73.3% vs unlimited.
- The deliberately tight cap increased wall time 7.5% vs baseline and
  4.7% vs the new unlimited path (less overlap). Seven loader budget waits
  per capped run. Single-cell gzip hashes identical across all nine runs.
- Baseline and unlimited times overlap across repeats; do not infer a
  significant uncapped performance regression or gain from these small samples.

### Bulk allocation kernel

100 cells, 92 FASTA record weights per cell, zero-weight records and varied
nonzero weights. The frozen pre-change loop and the production multinomial
function are compiled together with identical optimization flags.
Only allocation is timed; all assigned counts are checked.

| Fragments | Old allocation (s) | New allocation (s) | Kernel speedup |
|---:|---:|---:|---:|
| 10,000,000 | 0.547394 | 0.002796 | 196× |
| 100,000,000 | 5.384480 | 0.002468 | 2,182× |

Both kernel variants reported identical median peak RSS (14,848 KiB);
no meaningful allocation-memory improvement is demonstrated by this
small-state test. Note that Linux child RSS can include process startup,
so small differences would not be reliable. Time does not grow materially
with F in this fixture because the number of cell chunks and records is
similar. Actual numbers vary by compiler and processor.

### Whole sequencing stage: bulk PE150

4 MiB prepared fixture × four selected cells, 12x nominal total coverage,
335,544 reads, one worker, gzip 1, same options except byte cap disabled
for both variants. Median baseline 1.888 s vs candidate 1.931 s (2.3%
slower, within run-to-run variation); both measured 25.47 MiB peak RSS.
No end-to-end throughput gain established at this size. Large allocations
benefit most; ART generation/compression dominate this smaller workload.
Candidate bulk FASTQ hashes repeat exactly within the new build, but
intentionally differ from the previous allocator. All runs report identical
total read counts. See raw JSON for the individual measurements.

## Validation

- 66 PASS lines from the complete regression script (54 prior + 12 new),
  including fixed-seed cross-thread replay, GC/MDA and quality models and
  queue/cancellation/overflow checks. All four sequencer modes pass with
  a cap and with it disabled. Tests check peak charged bytes ≤ cap, zero
  remaining credits, actual FASTQ counts and matching mate IDs.
- Multinomial 12,000-trial check, N=200, probabilities (0.2, 0.3, 0.5):
  first-two observed means (40.0487, 60.0302), expected (40, 60);
  observed variances (32.1465, 42.0384), expected (32, 42);
  observed covariance -11.9834, expected -12.
- Cell-chunk comparison across 12,000 independent trials: old/new cell
  means 40.3009/39.9587, variances 320.369/323.940; exact totals, zero
  weights and invalid layouts verified. Tested 5-billion-fragment wide
  counters and extreme finite record weights.
- Four mutation replay checks passed. Fresh simulation integration
  reported SIMULATION_ONLY_PASS in 30.964 s: positive 2-cell 10x, matched
  1x subsample, negative 2-cell 10x; 76 generated mutations, no Del-Ins
  drawn in this particular seed. Summary reports contain budget and peak
  measurements. No BWA-MEM2, samtools, bcftools or Delly available here,
  so external caller validation not performed.
- Exact before/after integration equivalence: all eight directly generated
  positive/negative gzip files had identical SHA-256 hashes. Four Python
  subsampled gzip files differed as archives (gzip header metadata), but
  all four decompressed FASTQ SHA-256 hashes were identical.
- Targeted AddressSanitizer/UndefinedBehaviorSanitizer: instrumented
  sequencing.cpp, segment_context.cpp and the smoke test (including new
  header helpers), linked the other existing release objects. Statistical
  model suite and constrained single-MDA/bulk PE cases passed with zero
  sanitizer diagnostics. LeakSanitizer failed to initialize under the
  environment's tracing restrictions; reran with leak detection disabled.
  Not a fully instrumented whole-repo run or ThreadSanitizer race proof.
- No full GRCh38-scale resource run. Benchmarks measure the prepared-FASTA
  sequencing stage rather than the whole simulator (mutation construction
  can dominate peak memory). The final two major resource goals, total
  thread budgeting and avoiding full genome materialization, remain.

## Apply / build / reproduce

From the repo root, after the preceding patches and integration package:

```bash
git apply --check ~/Downloads/RadiSeq-byte-budget-multinomial.patch
git apply ~/Downloads/RadiSeq-byte-budget-multinomial.patch
make clean
make -j"$(nproc)"
make test
make -f Makefile -f tests/integration/integration.mk integration-replay
make -f Makefile -f tests/integration/integration.mk integration-simulation INTEGRATION_ARGS='--threads 4'
# In the configured downstream bioinformatics environment:
make -f Makefile -f tests/integration/integration.mk integration-test INTEGRATION_ARGS='--threads 16'
```

If the integration makefile is already included use `make integration-test`
and analogous targets without the extra `-f` flags. The local archive
lacked the root Makefile and profiler, so tests were built directly against
all applicable source objects using the equivalent flags.

Build the same benchmark driver against two independently clean builds.
Copy just `tests/pipeline_resource_benchmark.cpp` into the baseline checkout.
From the baseline root:

```bash
g++ -std=c++17 -O2 -fopenmp -pthread -DRADISEQ_BENCH_BASELINE -Iinclude \
  tests/pipeline_resource_benchmark.cpp \
  $(find objects -maxdepth 1 -name '*.o' ! -name 'radiSeqSimulator.o' ! -name 'radiSeqProfiler.o') \
  -lz -o objects/pipeline_resource_benchmark
```

From the candidate root:

```bash
g++ -std=c++17 -O2 -fopenmp -pthread -Iinclude \
  tests/pipeline_resource_benchmark.cpp \
  $(find objects -maxdepth 1 -name '*.o' ! -name 'radiSeqSimulator.o' ! -name 'radiSeqProfiler.o') \
  -lz -o objects/pipeline_resource_benchmark
g++ -std=c++17 -O2 -Iinclude tests/bulk_allocation_benchmark.cpp -o objects/bulk_allocation_benchmark
python3 tests/benchmark_queue_allocation.py \
  --baseline /absolute/path/to/baseline/objects/pipeline_resource_benchmark \
  --candidate objects/pipeline_resource_benchmark \
  --allocator objects/bulk_allocation_benchmark \
  --profile radiSeqData/HiSeqX \
  --out integration-results/resource-56 --repeats 3 --threads 1
```

The benchmark uses temporary prepared FASTAs/FASTQs (deleted after
successful runs) and retains logs/JSON. `--memory-scale-mib` increases
the synthetic chromosome sizes; `--threads` controls ART workers.
Use a fresh output path, do not benchmark with another simulation running,
and preserve the same toolchain/flags across both builds. For the final
human-genome acceptance test, measure whole-process RSS and disk space
with real representative SDD and mutation cases, varying the cap, GC/MDA
and worker count.

## Next steps

Total thread-budget management (#7): account for loader, dispatcher,
gzip writer, ART workers and nested OpenMP stages without accidentally
oversubscribing the user's CPU. #8 (edit maps) should target the full
genome copies and file-backed memory/timing that a queue cap cannot solve.
Optional GUI remains out of scope.

## Follow-up: roadmap improvements 7–8

See [shared reference, edit maps and phase thread budgets](reference-edit-map-changelog.md)
for the next incremental patch. It retains the byte-budget admission boundary
and bulk multinomial allocation while removing per-cell MutaGen genome copies.
The resource figures above remain historical measurements of the previous
stage; they are not estimates for the current edit-map mode.
