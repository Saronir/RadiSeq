# RadiSeq — native worker pool and SDD reference edit maps

**Roadmap follow-up, 2026-12-19**

Incremental update on the reference/edit-map and phase-thread-budget release
([previous changelog](reference-edit-map-changelog.md)). Local comparison
baseline: reconstructed commit `3f9b27e4ee35455557a32be116597afa163b97be`
and executable SHA-256
`24259e2004ef18ae895ffe787ae1dd5047a0a63069068440e2e43a2677ab3f9e`.
Apply after improvements 7–8, not to the original main branch.

## Changes

| ID | Area | Change |
|---|---|---|
| NATIVE01 | `include/thread_pool.h`, simulator, sequencing | A single persistent C++17 worker pool per simulator run handles SDD cell tasks and all ART pipeline tasks (loader, dispatcher, workers, writer). Futures convey exceptions. No nested submissions/waits. Zero pool workers executes inline. Standalone sequencing callers get their own pool if none is supplied. |
| NATIVE02 | SDD parsing, reference weights, tests | Remove all active OpenMP pragmas, runtime calls and include directives. Reference chromosome-weight normalization is a small deterministic serial reduction. No separate OpenMP or ART-worker creation per cell. |
| NATIVE03 | `Makefile.native` | Standalone native C++17/pthread/zlib build, with dependency tracking and separate objects; existing branch-specific Makefile is not overwritten (not present in supplied source). Default link needs neither libgomp nor libomp. |
| SDD01 | `sddfile_handler.h/cpp`, `fileio.cpp` | Replace thread-group temporary/permanent damage vectors and atomic shared counter with per-exposure, per-category vectors. Each pool task streams only its exposure range, merges input files, sorts and deduplicates sites before publication. Use chromosome-local coordinates, checked field/type/range parsing, EOF-safe exposure indexing, rounded model chromosome lengths and compatible-merge-header validation. |
| SDD02 | SDD dose scaling | Per-exposure/per-file RNG seeded independently of scheduling and ART/MutaGen. Preserve prior category-uniform then site-uniform thinning law, with bounded swap/pop removals. Reject invalid negative/nonfinite dose; when actual dose <= expected leave damages unchanged (thinning cannot add damage). Zero dose handled without division/hang. |
| SDD03 | `genome_edit_map.h`, `fastafile_handler.cpp`, simulator | Construct SDD segments directly from shared immutable reference ranges, with one shared N literal for masked bases; no per-cell full genome or copied chromosome. Record lengths and GC weights calculated before sequencing; active records materialized only after previous byte-budget admission. |
| SDD04 | Strand-break correctness | Always emit the final nonempty segment; apply reverse-strand break at L−k instead of k; mask strand A at k−1 or strand B at L−k. Preserve both strands' full reference lengths before sequencing. Ignore sites beyond the corresponding reference chromosome with a warning/count rather than shifting them into the next chromosome. |
| SDD05 | `sdd_edit_maps` | New default true; false streams exactly the same corrected map records to per-cell FASTA. Storage estimate removes SDD per-cell FASTA reservation when enabled. Compatibility mode is not a restore of the old broken segmentation algorithm. |
| VALID01 | Tests | Independent materialized oracle, 2000 randomized SDD fixtures, base damage/multiple cuts/terminal and reverse orientation, bounds, GC, dose RNG and pool lifecycle/exception tests; positive SDD full simulator parity, corrected break invariants, merged/dose-adjusted scheduling invariance and malformed record handling. |
| PERF01 | Tests | Full-process benchmark on identical base-damage-only SDD genomes (two lesions per cell), as well as MutaGen replay and benchmark against the preceding stage. |

## Execution model and memory semantics

One main/coordinator thread owns the pool throughout the run. Reference
construction and MutaGen generation remain serial (no changes to MutaGen's
serial mutation RNG or truth ordering). SDD tasks operate on one exposure at
a time, in bounded batches of at most available pool workers and configured
phase limit. Each task reads separate input streams, owns damage vectors and
returns a map; coordinator publishes completed maps in cell order. There
are no per-SDD nested teams, no concurrent append to the registry and no
shared RNG for dose adjustment. One very large exposure is currently parsed
serially by one worker; parallelism is across exposures rather than within
one exposure. This tradeoff should be profiled for unusually dense SDDs.

For sequencing the same native pool hosts all logical worker/helper roles.
Block-local read RNG, ordered output, byte-budgeted segment leases and
bounded queues are unchanged. Worker tasks do not schedule nested jobs.

```ini
# Existing opt-in whole-run native thread budget (main included)
total_thread_budget = 16
# If budget is 0, this remains the legacy ART worker count
number_of_threads = 4

# Both enabled by default
mutation_edit_maps = true
sdd_edit_maps = true

segment_memory_budget_mib = 512
```

| Total budget | Native worker pool | ART roles |
|---:|---:|---|
| 0 | number_of_threads + 3 | requested ART workers, 3 pipeline helpers; main additional |
| 1 | 0 | inline main |
| 2–4 | budget − 1 | ART workers; main fuses loading, dispatch and writing |
| 5+ | budget − 1 | budget − 4 ART workers, 3 helpers; main additional |

No retained idle OpenMP team, no phase-boundary pool pause, and no hidden
nested team. The helper and ART tasks are logical roles on the same pool,
not separately created native threads. The prior 0 mode remains compatible
for users specifying the ART worker count rather than whole-run threads.

SDD chromosome-local damage locations and boundary mapping use the same
one-based genomic base coordinate convention as the original TOPAS-style
parser: a backbone break at k denotes the bond after genomic base k;
reversing an L-base strand maps that bond to L−k. Base masking uses
k−1 or L−k, respectively. A boundary at chromosome end does not create a
zero-length segment. Model-chromosome positions must be valid; a valid
model site beyond a shorter reference chromosome is counted and ignored.
This intentionally changes broken historical cases: the old SDD builder
omitted a tail if the final break was reached, split the reverse strand at
the non-reversed offset, and used cumulative model lengths to locate sites
in a differently sized reference. SDD data using other coordinate/strand
conventions needs explicit verification before scientific use. Dose-adjusted
results also change in seed-level details because a scheduling-dependent
shared RNG race was removed. Fixed-seed new outputs are stable across budgets.

Reference template creation still writes one normalized template file;
the segment context can still materialize an admitted strand/segment.
The memory budget bounds charged contexts, not all process RSS, map metadata
or SDD parsing arrays. SDD one-exposure tasks retain actual damage vectors,
not full genomes. GC weight calculation may still scan reference pieces
when GC bias is enabled. Mixed SDD/MutaGen sample-selection precedence is
unchanged; this patch does not define combined mutation injection into a
single SDD-damaged cell.

## Benchmarks

GCC 14.2, C++17 -O2, pthread, zlib; 9 visible logical CPUs. Median of three
interleaved, nonconcurrent full-process runs. Peak RSS via wait4; scratch
allocated bytes (FASTA files only) and native thread maxima sampled every
15 ms. Input reference/final FASTQ output not part of scratch. Baseline is
the immediately previous release, with MutaGen edit maps but legacy SDD
FASTA + OpenMP. Baseline/candidate identical seed and output profiles.

For SDD speed comparisons use **base damage only**: baseline terminal
strand-break bug would make comparisons with break events unequal in work.
Corrected strand breaks have separate coordinate and conservation tests.
Do not extrapolate the runtime or peak RAM figures to GRCh38 or dense
SDD damage; measure on the target hardware.

### SDD A: 29,899,930 haploid bp, four cells, 0.02x per cell

15,600 paired-end fragments; identical FASTQ gzip hashes across all modes.

| Configuration | Wall s | RSS MiB | Scratch MiB | Native threads |
|---|---:|---:|---:|---:|
| Previous OpenMP + SDD FASTA | 2.843 | 814.24 | 577.48 | 11 |
| Pool + edit maps | 0.768 | 158.37 | 115.49 | 8 |
| Pool + compatibility FASTAs | 2.461 | 244.97 | 561.82 | 8 |
| Pool + maps budget 4 | 0.953 | 158.34 | 115.49 | 4 |
| Pool + maps budget 8 | 0.828 | 158.38 | 115.49 | 8 |

3.70x speedup, 80.6% lower peak RSS, 80.0% lower scratch allocation
for the default SDD map mode. The new FASTA compatibility writer itself
uses reference-backed edits and streams without the old padded mappings.

### SDD B: 2,989,993 haploid bp, two cells, 1x per cell

38,992 paired-end fragments; identical outputs.

| Configuration | Wall s | RSS MiB | Scratch MiB | Native threads |
|---|---:|---:|---:|---:|
| Previous OpenMP + SDD FASTA | 0.792 | 56.47 | 34.68 | 9 |
| Pool + edit maps | 0.773 | 25.66 | 11.55 | 8 |
| Pool + compatibility FASTAs | 0.751 | 34.35 | 33.87 | 8 |
| Pool + maps budget 4 | 0.984 | 19.77 | 11.55 | 4 |
| Pool + maps budget 8 | 0.740 | 25.18 | 11.55 | 8 |

54.6% lower peak RSS and 66.7% less scratch. Approx. 2.5% speed difference
is small at this scale (read generation dominates). Lower thread budget
reduces concurrency and can slow the simulator.

### MutaGen regression workload: 29,899,930 bp, four cells, 0.02x per cell

15,590 paired-end fragments; parsed metadata, truth and gzip FASTQ hashes
all identical to previous edit-map release.

| Configuration | Wall s | RSS MiB | Scratch MiB | Native threads |
|---|---:|---:|---:|---:|
| Previous MutaGen maps, 4 ART workers | 0.788 | 158.43 | 115.49 | 11 |
| Native pool, MutaGen maps, 4 ART workers | 0.811 | 158.35 | 115.49 | 8 |
| Native pool, MutaGen FASTA | 3.168 | 244.48 | 561.68 | 8 |
| Native pool + maps budget 4 | 0.929 | 158.35 | 115.49 | 4 |
| Native pool + maps budget 8 | 0.796 | 158.39 | 115.49 | 8 |

MutaGen map mode already had low memory and scratch: small ~3% slowdown in
median wall time, not a meaningful throughput improvement on this short
test. The unified pool reduces sampled native-thread count 11 -> 8.
The small repeated synthetic benchmark is not proof of performance at
all coverages or dense damage populations.

## Validation and application

- Native source/test scan: zero active OpenMP pragmas/calls/includes.
- 69 prior sequencing/statistical/queue/storage checks passed, including
  one-credit budgets and cancellation.
- Four generated-mutation replay checks passed.
- 2,000 randomized SDD materialized oracle cases, pool worker reuse/exception
  propagation and dose thinning/parser checks passed.
- Four-mode positive SDD base-damage legacy equivalence, corrected break
  cases (one and three cells, all five tested budgets 1/2/4/5/8), map/FASTA
  equivalence, actual-dose merged deterministic runs, malformed SDD worker
  exception and no partial FASTQ/deadlock all passed.
- Forced MutaGen replay all six mutation classes, GC/MDA, four modes and
  budgets plus benchmarks preserved identical gzip FASTQs and truth.
- Targeted ASan/UBSan tests passed, including instrumented SDD parser and
  builder, pool lifecycle, 2,000 SDD oracle cases and 45,000 MutaGen piece
  edits. Leak detection was disabled in the sandbox; this is not a full
  sanitizer pass of the entire simulator or a thread-sanitizer race proof.
- Fresh simulation-only integration passed (32.54 s, 76 mutation events
  across five classes; forced replay separately covers Del-Ins). Eight
  directly generated gzip FASTQs and four decompressed downsampled FASTQs
  match the previous release; negative control contains no mutation truth.
- Clean patch application and independent `Makefile.native` build produced
  executable SHA-256
  `6a50c56813f7502ea9cf0881c09b934385e920b988607c7a0b319cf79b693e84`,
  byte-for-byte identical to the benchmarked executable. `ldd` has neither
  libgomp nor libomp.
- External BWA-MEM2, samtools, bcftools and Delly are unavailable here; full
  downstream caller and GRCh38-scale validation still need to run on target
  system.

```bash
git status --short
git apply --check ~/Downloads/RadiSeq-native-sdd.patch
git apply ~/Downloads/RadiSeq-native-sdd.patch
make -f Makefile.native clean
make -f Makefile.native -j4
ldd ./RadiSeq
```

Rebuild all objects because parameter and SDD metadata structures changed.
Use supplied standalone Makefile to avoid any pre-existing `-fopenmp` flags
in branch-specific builds (or remove those flags from the existing local
Makefile). Keep previous executable and its matching radiSeqData for
benchmark comparisons. No group-repo push was made.

## Cumulative personal-main integration

The personal `Saronir/RadiSeq:main` integration combines the sequencer
refactor and successive hardening/performance releases into one source
update. It preserves existing example inputs, profiler source, figures,
license and history. The root Makefile now delegates to the native build
(C++17, pthread, zlib, default -O2) and retains the RadiSeqProfiler target.
It adds `make test`, including both edit-map oracles, and the integration
targets. Previously committed executables are removed from version control
and ignored, so new checkouts must build from source rather than use
stale binaries. Existing example and analysis data are retained.

This integration uses the validated cumulative MutaGen defaults (mutation
generation is explicitly enabled by user parameters, not by the old
nonzero defaults in main). See the bundled mutation parameter example.
