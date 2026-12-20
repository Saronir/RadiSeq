# RadiSeq queue-engine hardening — changes and validation

## Base and installation

This is a follow-up to `RadiSeq-MutaGen-queue-upgrade.patch`, with the previously supplied `RadiSeq-integration-test.zip` already extracted. It does not replace the Makefile, change the four sequencing modes, change the coverage convention, introduce a GUI or add external C++ dependencies. Apply from the repository root with `git apply --check` first. Do not apply the older batch-engine patch. Use a clean working tree and a new branch; use a fresh output directory for all simulations. Update parameter files that use a dummy nonexistent `input_mutations_path` to `none` (or `""`). A real but nonexistent path is now an error.

## Detailed change log

| ID | Type | Files | Before → after | Validation |
|---|---|---|---|---|
| C01 | Correctness | `source/sequencing.cpp` | Dropped fragments after 100 attempts, even with exit 0 → strict coverage accounting, early failure on exhausted retries or impossible segment, configurable explicit per-cell deficit tolerance; current unfinished FASTQ handles are removed on exceptions. | Infeasible length, short record, accepted/denied deficit tests. |
| C02 | Correctness | `source/art_framework.cpp`, `source/sequencing.cpp` | Sample from full fragment CDF then reject long fragments, or synthesize an ad hoc short fragment → sample from conditional positive CDF mass at lengths fitting the segment; no positive mass is an error/deficit. Existing clamp to read length for short nominal fragment lengths is retained. | Rare feasible mass with one attempt; impossible distribution test. |
| C03 | Input validation | `source/fileio.cpp` | Duplicate lengths, negative masses and malformed values could corrupt empirical distributions → explicit rejection. | Duplicate length rejection; existing interpolation test. |
| C04 | Configuration | `include/parameter_handler.h`, `source/parameter_handler.cpp`, `radiSeqData/NGSDefaultParameters.txt`, `source/fileio.cpp` | Fixed job and queue settings → typed `SequencingPipelineConfig`, strict range parsing, user overrides, effective configuration recorded in summary. | 1-credit/1-slot test, gzip 0 vs 9 invariance, invalid input tests. |
| P01 | CPU / allocations | `source/sequencing.cpp`, `source/art_framework.cpp`, `include/art_framework.h` | Allocate quality and position vectors per read, create intermediate FASTQ record, lookup empty indel map per base → worker buffers, direct FASTQ append, no-indel string assignment. | All existing regressions; identical compressed output on controlled before/after replay. |
| P02 | Peak memory | `source/fastafile_handler.cpp` | Copy all chromosome strings before clearing for JSON → copy only IDs and mutation metadata; move loaded strand strings; reverse complementary-strand storage in place on writing, then restore. | Metadata contains no genome strings; replay and 29.9 Mbp memory benchmark with identical output. |
| R01 | Reproducibility | `include/random_generator.h`, `source/parameter_handler.cpp`, `source/fastafile_handler.cpp` | Active MutaGen samplers independently seeded by `random_device` and insertion DNA by `srand(time)` → one dedicated serial MutaGen stream derived from configured seed, separate from sequencing. | Identical JSON, truth rows and compressed FASTQs across 1/4 workers; identical mutations across 0.25x/0.5x. |
| R02 | Replay | `source/radiSeqSimulator.cpp`, `source/parameter_handler.cpp`, `source/fastafile_handler.cpp`, integration template and runner | Missing JSON silently generated mutations; zero rates bypassed JSON → explicit missing-file failure; nonempty JSON path activates replay even when generation rates are zero. One saved cell per JSON, so require exactly one cell to mutate. `none`/`None`/`NONE`/`""` disable replay. Negative mutation-cell count or count above population rejected. | Saved JSON replay at zero rates gives identical output; missing-path failure. |
| R03 | GC model | `source/support_functions.cpp`, `source/fastafile_handler.cpp` | Integer division in GC fraction, arbitrary partial-bin cutoff and resetting aggregate on all-N bin; damaged/mutated weights used `L(1+B)` while reference used `LB` → whole-record known-base GC fraction consistently used for coarse allocation; damaged, mutated and reference weights use `LB`; no divide by zero on all-zero reference/damaged weights. Local GC start-position bins remain unchanged. | Direct exact fraction and reverse-complement test; existing GC-enabled sequencing regressions. Distribution-level validation outstanding. |
| C05 | Termination | `source/mutationfile_handler.cpp` | One-chromosome balanced translocation could loop indefinitely → reject when a translocation is drawn with fewer than two chromosomes. | Code review; targeted standalone full CLI test still outstanding. |
| V01 | Verification | `tests/sequencing_smoke.cpp`, `tests/test_sequencing.py`, `tests/integration/` | Existing 29 checks → 39 direct checks plus four replay checks, fresh positive and negative simulation, optional resource benchmark script. | Results below. |

## Configuration reference

Put these overrides in a user parameter file (the bundled default file also documents them).

| Key | Default | Accepted range / effect |
|---|---:|---|
| `fragments_per_job` | 4096 | 1–65536; fragments = reads in SE and pairs in PE; changes block RNG partition and thus exact reads. |
| `segment_queue_capacity` | 2 | 1–64; number of prepared chromosome contexts buffered, not byte limit. |
| `work_queue_capacity` | 0 | 0–1024; 0 = automatic (twice worker count, minimum 2). |
| `output_queue_capacity` | 0 | 0–1024; same automatic rule. |
| `max_inflight_blocks` | 0 | 0–1024; hard credit count including running and reorder-buffer blocks; auto = twice workers, minimum 2. |
| `gzip_compression_level` | 3 | 0–9; gzip output remains gzip at level 0. |
| `preserve_block_order` | true | true/false; false writes completed blocks sooner, changes FASTQ order but keeps mates paired. |
| `max_attempts_per_fragment` | 10000 | 1–1000000; bounds attempts for each requested fragment. |
| `maximum_fraction_failed_fragments` | 0.0 | [0,1); per-cell deficit tolerance; zero is strict, a total loss is always an error. |

Example low-memory profile (starting point, not benchmarked on GRCh38):

```ini
number_of_threads = 8
fragments_per_job = 2048
segment_queue_capacity = 1
work_queue_capacity = 4
output_queue_capacity = 4
max_inflight_blocks = 4
gzip_compression_level = 3
preserve_block_order = true
max_attempts_per_fragment = 10000
maximum_fraction_failed_fragments = 0.0
input_mutations_path = none
```

To estimate only the reserved uncompressed FASTQ block payload, use `inflight * fragments_per_job * (2 * read_length + 96) * mates`. This is not a process memory limit: chromosome strings, MDA vectors, mmap pages, gzip buffers, and other data are additional. The loader, dispatcher, and writer also run beside the configured ART worker threads; the thread count is not a strict total thread budget. Keep `fragments_per_job` and `preserve_block_order` unchanged for exact sequencing replay. Queue capacities and gzip level affect scheduling/compression but not the generated record multiset; gzip bytes can differ with compression level. A failed run can leave earlier completed cells and diagnostic files; do not consume its output as a complete dataset.

## How to verify

```bash
make clean
make -j"$(nproc)"
make test
make -f Makefile -f tests/integration/integration.mk integration-replay
make -f Makefile -f tests/integration/integration.mk integration-simulation INTEGRATION_ARGS='--threads 4'
# In your bioinformatics environment:
make -f Makefile -f tests/integration/integration.mk integration-test INTEGRATION_ARGS='--threads 16'
```

If the integration fragment is already included in the Makefile, use `make integration-replay`, `make integration-simulation`, and `make integration-test` instead of passing it a second time. The replay test uses temporary directories and automatically removes them. The full integration runner creates a unique new output directory. Its low-depth dataset is a subsample, not an independent low-depth simulation.

### Measured verification (Linux, GCC 14.2, C++17, OpenMP, pthread, zlib, -O2)

The local upload omitted the root Makefile and profiler source; the main executable and direct smoke executable were built from all applicable source files with equivalent compiler/linker flags. 39 direct test scenarios passed; 4 replay checks passed; fresh 2-cell mutated 10x, matched 1x, and 2-cell negative 10x simulation-only test passed in 34.73 s. 76 mutation events were generated (21 inversions, 17 short insertions, 20 short deletions, 7 long deletions, 11 translocations). All six classes are enabled but no Del-Ins was drawn in this particular run; this is not a six-class acceptance test. The prior caller tools are not installed in this environment, so BWA-MEM2/SAMtools/bcftools/Delly validation was not rerun. `SIMULATION_ONLY_PASS` is not a full integration pass.

### Resource comparison

Baseline is the previous unified queue engine, not the original legacy implementation. Both builds used the same compiler flags. A 29,899,930 bp haploid reference, single cell, 0.05x, four workers, same saved mutation JSON, default gzip level, GC disabled: baseline 373696 KiB peak RSS and 1.66 s wall time; candidate 270416 KiB and 1.36 s. Peak RSS decreased 27.64% (365 to 264 MiB). Mutation metadata hash, semantic truth-row hash and both gzip FASTQ hashes matched exactly. This is a single before/after measurement on a small synthetic genome; timing is not a reliable general speedup estimate.

A sequencing-only test of 341332 reads (bulk PE150, four workers, 512-bp toy records, empirical lengths 200–400, zero indel rates, GC disabled, 3 repeats per build) had median wall time 1.73 s before and 1.70 s after. RSS varied between runs and did not show a meaningful reduction. See supplied JSON and TSV for exact data. These are synthetic microbenchmarks; do not extrapolate to GRCh38.

To reproduce whole-process memory comparison with two independently built checkouts (Linux `/usr/bin/time`):

```bash
python3 tests/integration/benchmark_resources.py \
  --baseline /path/to/pre-hardening/RadiSeq \
  --baseline-data /path/to/pre-hardening/radiSeqData \
  --out integration-results/resource-comparison \
  --scale 10 --threads 4 --repeats 3
```

This uses fresh synthetic reference and mutation truth, alternates run order, requires identical truth and FASTQ hashes, and reports peak RSS in KiB. Do not use GC bias or infeasible fragment distributions to compare exact outputs across these versions, because these behaviours were intentionally changed.

## Remaining issues / next steps

- Scientific validation: controlled GC-coverage and MDA distribution tests; empirical fragment-size/orientation tests, per-cycle quality and error-rate distributions, exact per-cell allele and breakpoint truth matching, and actual aligner/caller sensitivity/precision. The GC change is a model correction, not verified biological equivalence.
- Full pipeline reproducibility is verified for the zero-damage synthetic configuration and active serial MutaGen helpers, not for all SDD-damage paths or all compiler/library builds. Unused legacy random helpers remain; do not invoke the dedicated mutation engine concurrently. Raw truth-report file headers contain pointer addresses, so compare parsed rows or JSON instead of raw report hashes across independent runs.
- The one-JSON replay constraint is intentional; multi-cell replay manifests and strict schema/reference identity checks remain future work. A replay JSON created with a different reference can resolve normalized positions differently; the current format does not bind to a reference hash.
- Disk estimate in `checkStorageSize` needs redesign: it omits mutation FASTAs and uses a summary length before it is set. Also review cell-selection without replacement, SDD/MutaGen population interaction, unknown-base and error thresholds (legacy options not active), and quality-CDF edge cases. No changes to SDD physics in this patch beyond GC weighting.
- Resource targets: genome-wide immutable reference with edit intervals, byte-budgeted segment caches, compact quality arrays, efficient bulk multinomial allocation, FASTA scanning, compression parallelism, and explicit total thread budget. These need benchmarks and/or scientific tests before implementation. Current memory remains proportional to the full mutated genome, not constant.
- Current integration checks are permissive smoke thresholds; add calibrated false-positive/sensitivity thresholds and per-cell matching after collecting caller baseline. No whole-human-genome run, sanitizer run, or actual downstream calls performed here.
- GUI later: expose typed pipeline settings with validation and config import/export, not a separate set of simulation defaults. Nothing GUI-specific added now.
