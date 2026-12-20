# RadiSeq follow-up: scientific model regression and resource preflight

**Follow-up:** roadmap items 5–6 are now implemented and benchmarked in
[queue and bulk allocation changelog](queue-allocation-changelog.md).
The table below records the status at the time of this previous batch.

## Base and scope

Apply **after** the live MutaGen queue upgrade, integration test package and
queue-hardening patch. The source base was reconstructed from the supplied
live archive and those patches. The original local archive lacks the root
Makefile, README and profiler source; this patch does not modify or replace
them. No new command-line parameters or dependencies are introduced.
The four sequencer modes, coverage convention, FASTQ naming, mutation JSON
format and queue configuration remain unchanged. The changes are source-level
only; the original local parameter files can be retained.

## Nine-improvement register

| # | Improvement | This batch |
|---|---|---|
| 1 | Statistical GC-bias validation | Implemented, including genome GC peak correction; model tests pass. |
| 2 | MDA distribution validation | Implemented; model tests pass. No empirical recalibration. |
| 3 | Storage estimation | Implemented; staged estimates, preallocation and write checks. |
| 4 | Contiguous per-cycle quality CDFs | Implemented, exact sampling replay and benchmark. |
| 5 | Byte-budgeted segment queues | Pending; existing count/credit bounds unchanged. |
| 6 | Efficient bulk multinomial allocation | Pending. |
| 7 | Total thread-budget management | Pending. |
| 8 | Immutable reference/mutation edit maps | Pending; full genome materialization still used. |
| 9 | Optional configuration GUI | Deferred until engine/configuration are stable. |

## Detailed change log

| ID | Files | Previous behavior → new behavior | Scientific/operational impact |
|---|---|---|---|
| GC01 | `fastafile_handler.{h,cpp}` | Equal-weight mean of chromosome GC fractions → sum of GC bases divided by known A/C/G/T bases, including actual chromosome-copy multiplicities. The reverse-complement pass already counted known bases; reuse it, no additional sequence scan. | GC-biased simulations can legitimately change for the same seed; the reported genome GC fraction changes even in zero-bias runs. No change to sequence content. |
| GC02 | `tests/statistical_models.h` | Previously just checked exact GC calculation and successful reads → quantitative comparison of actual SE/PE start frequencies against the independent triangular weight × eligible starts distribution. | Two slopes, unequal partial bin, all-N bin, zero-mass bins, paired mate eligibility and coarse reference GC/length weights. |
| MDA01 | `tests/statistical_models.h` | Previously only MDA smoke runs → analytic amplicon-mixture regression, sparse primer count, positive normalized CDF, reproducibility, seed sensitivity, low-coverage primer count, GC-biased primer draws and PE boundary fallback. | No production MDA algorithm changed. Validates implementation against the existing approximate model, not physical amplification data. |
| IO01 | `support_functions.{h,cpp}`, `radiSeqSimulator.cpp` | Reference length was zero at storage check; ignored mutation FASTAs; used shell `df/awk`, counted existing template again and counted all SDD exposures → explicit reference-length-based estimates in three stages, actual number of damaged genomes built, enabled mutation count, rounded read estimate, checked arithmetic and POSIX `statvfs`. | Known reservation can fail before expensive allocation; raw-equivalent output estimates are advisory because gzip depends on content. Shell injection/path quoting removed from the disk checker. |
| IO02 | `fileio.cpp` | Sparse mmap resize could succeed before allocating space; pointer arithmetic stepped beyond map; lost resize padding length and leaked resize fd → preallocate backing storage with `posix_fallocate` where supported, checked offsets and growth, close descriptor, fill new bytes correctly. | Detect reservation failures instead of risking SIGBUS on ordinary full disk. Unsupported filesystems warn and retain fallback; concurrent writers/quotas can still cause failure. |
| IO03 | `fastafile_handler.cpp`, `fileio.cpp`, `mutationfile_handler.cpp` | Buffered final writes and damaged mmap sync could fail silently → check close/write status of altered FASTA, summary, mutation report and JSON; fail on damaged mmap sync error. | Partial output from failed runs must not be treated as complete. This is error checking, not transactional output or fsync of all files. |
| Q01 | `quality_distribution.h`, `art_framework.{h,cpp}`, `fileio.{h,cpp}` | Node-based maps for every quality profile cycle → contiguous sorted CDF entry arrays and binary search. Same integer scale, draw range, rounding and first-score behavior on duplicate quantized keys. | Compatible valid profiles yield identical quality draws. Per-cycle allocations remain (one vector each), but tree-node allocations/pointer chasing are removed. |
| Q02 | `fileio.cpp`, `tests/test_sequencing.py` | Malformed trailing tokens, negative unsigned values, unordered scores could slip past parser → strict integer parsing and ascending score validation. | Properly formatted profiles unchanged; malformed custom profiles now fail. |
| T01 | `tests/sequencing_smoke.cpp`, `tests/statistical_models.h`, `tests/test_sequencing.py`, `tests/quality_benchmark.cpp` | Added scientific and storage regression cases and a standalone quality-sampling benchmark. | Included in existing `make test` via smoke executable; clean build required after patch. |

## Storage estimate semantics

Three checks print **additional** bytes needed relative to current free space:

1. Before reference-template creation: known reservation of four times the reference FASTA file size (existing template policy).
2. After the template: remaining damaged mmap reservations (template size + 10,000 bytes per built cell), nominal mutation FASTAs (template size × enabled mutations), raw-equivalent FASTQ estimate.
3. Before sequencing: FASTQ only. Bulk target uses rounded total reads and complete pairs; single-cell uses the length of the reference or logical size of altered FASTAs, the existing coverage convention and an allowance for pair rounding per record.

Raw-equivalent FASTQ estimate = estimated reads × (2 × read length + 96). The
96-byte overhead is a heuristic for read identifiers and formatting. It is
not a hard maximum on gzip output or total disk usage. Altered FASTA sizes may
include padding and headers, and mutation sizes may grow. Metadata and
filesystem allocation overhead are not separately modeled. The check fails
when a known scratch reservation cannot fit; it **warns** when the advisory
combined estimate exceeds free space. This deliberately avoids refusing large
runs that could fit using compression. Keep headroom for other processes,
metadata, filesystem overhead and the bioinformatics pipeline, which uses
additional storage that RadiSeq cannot estimate. The existing template and
damaged FASTA storage strategy still requires full on-disk genome copies.

## Scientific regression details

- Unequal reference example: 100 G, 300 A and 100 N → known-base genome GC
  fraction = 100/400 = 0.25 rather than mean chromosome fraction 0.5.
- GC starts: count true mapped start positions of uniquely identifiable
  synthetic reads, with sequencing errors/artifacts disabled. Fixed PE
  fragment length, exact mate geometry, and conditional rejection of zero-mass
  mate-start bins are checked. Independent expected start weights include
  partial final bins. Four runs × 100,000 accepted fragments.
- MDA: uniform control, SE/PE amplicon mixtures, and combined GC/PE boundary
  fallback; four runs × 100,000 accepted fragments. Expected probabilities
  use the sampled primer masses and inclusive 12,000-bp offsets of the active
  model; the primer-location distribution is also checked against independent
  GC weights across 40,000 draws. With sparse 25-primer MDA and 5 kb bins,
  relative RMS deviation from uniform was 0.927 (SE), 0.920 (PE), versus
  0.0183 uniform. This deliberately sparse synthetic stress test is not a
  calibrated WGA experiment.
- Each start-count bin must fall within six binomial standard deviations plus
  four reads; draws with exact zero theoretical mass are rejected. Fixed
  seeds and tolerance are intended to avoid flaky acceptance tests. Maximum
  observed standardized error across the eight 100,000-fragment tests: 2.35.
  The conditionally calculated MDA mixture does not establish that the
  primer/amplicon model is biologically correct; comparison to real scWGS
  coverage distributions remains a separate scientific task.
- Quality CDF: 100,000 two-cycle draws, different per-cycle weights, zero
  frequency entries, exact integer CDF compatibility and malformed token
  checks.
- Storage: read rounding, mutation/damaged contributions, integer overflow,
  filesystem path with spaces and quotes, artificially impossible mmap
  reservation, real mmap grow/write/padding and Linux /dev/full buffered
  write failure. An actual filled filesystem was not created.

## Build and validate

From the local repo after previous patches are applied:

```bash
git apply --check ~/Downloads/RadiSeq-validation-performance.patch
git apply ~/Downloads/RadiSeq-validation-performance.patch
make clean
make -j"$(nproc)"
make test
make -f Makefile -f tests/integration/integration.mk integration-replay
make -f Makefile -f tests/integration/integration.mk integration-simulation INTEGRATION_ARGS='--threads 4'
# In the installed bioinformatics environment:
make -f Makefile -f tests/integration/integration.mk integration-test INTEGRATION_ARGS='--threads 16'
```

If `Makefile` already includes `tests/integration/integration.mk`, use ordinary
`make integration-replay`, `make integration-simulation`, `make integration-test`.

Measured locally with GCC 14.2, C++17, -O2, OpenMP, pthread and zlib; main
and smoke executables built directly against all applicable objects because
the live archive omitted the Makefile/profiler. The regression script emitted
54 PASS lines (including multiple composite checks), the mutation replay
script four PASS lines. All four modes were compared with the pre-array
quality sampler on a fixed-seed prepared-FASTA test: all gzip FASTQ SHA-256
hashes matched. The 2-cell positive 10x, paired 1x subsample, and 2-cell
negative 10x integration simulation completed in 33.197 s and reported
`SIMULATION_ONLY_PASS`, with 76 mutation events across five classes (no
Del-Ins randomly drawn), nominal mutated coverage ratios 0.9954 and 0.9974
and no negative-control mutations. No BWA-MEM2, samtools, bcftools or Delly
installed here, so full downstream integration and false-positive/sensitivity
validation are outstanding. No GRCh38 or sanitizer run in this batch.

## Quality-sampling microbenchmark

Linux GCC 14.2, identical compile flags, 30 million quality draws per run,
five alternating baseline/candidate repeats per profile, same seed.
FNV-1a hash of sampled scores identical for all repetitions.

| Profile (R1, 150 cycles) | Map median seconds | Array median seconds | Runtime reduction |
|---|---:|---:|---:|
| HiSeqX | 0.335331 | 0.292554 | 12.8% |
| HiSeq2500_v150 | 0.451844 | 0.418203 | 7.4% |
| NovaSeq6000 | 0.531907 | 0.396358 | 25.5% |

These are sampling-and-hashing timings, not whole-simulator speedups or
memory measurements. Baseline uses the pre-array map API (other scientific
and storage changes do not affect this isolated timing). Individual repeats
vary. To reproduce on two clean independently compiled trees, copy
`tests/quality_benchmark.cpp` into the baseline tree and compile in each:

```bash
g++ -std=c++17 -O2 -fopenmp -pthread -Iinclude \
  tests/quality_benchmark.cpp \
  $(find objects -maxdepth 1 -name '*.o' ! -name 'radiSeqSimulator.o' ! -name 'radiSeqProfiler.o') \
  -lz -o objects/quality_benchmark
objects/quality_benchmark radiSeqData/HiSeqX_R1.txt
objects/quality_benchmark radiSeqData/HiSeq2500_v150_R1.txt
objects/quality_benchmark radiSeqData/NovaSeq6000_R1.txt
```

Alternate the trees and compare medians/hash values. Build flags and compiler
versions should match; hash comparisons across C++ standard libraries are
not guaranteed.

## Outstanding modeling and engineering concerns

The GC/MDA tests cover the implemented start-position model and reference
coarse weights, not the complete per-cell coverage distribution on real
genomes. Coarse GC allocation in bulk and local GC weights are different
levels, and single-cell mode retains length-based segment read targets.
Entirely unknown segments with GC enabled can be unsequenceable; the strict
fragment accounting policy from the preceding hardening patch still applies.
Biological calibration, exact per-allele/SV truth matching, empirical
fragment/quality/error distribution checks beyond these controlled cases,
and mixed SDD/MutaGen cell population selection still warrant dedicated
work. Storage checks do not guarantee successful future writes. No GUI was
added. The next patch should implement **#5 byte-budgeted segment contexts**
including jobs that hold references to already dequeued segments, before
tackling the bulk allocation algorithm.
