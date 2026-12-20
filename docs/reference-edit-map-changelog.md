# RadiSeq — shared reference genome, mutation edit maps and phase thread budgets

**Roadmap improvements 7 and 8 — 2026-12-19**
Incremental upgrade following the byte-budgeted queue / bulk multinomial
allocation patch. Previous changes are documented in
[queue-allocation-changelog.md](queue-allocation-changelog.md).
The local comparison baseline is reconstructed commit
`bbf45f24a511346e27e7f2b2a576a840ce737242` (the improvements 5–6 source).
Apply this patch on top of that source, not the original main branch.

## 1. Changes, by feature

| ID | Source | Change |
|---|---|---|
| REF01 | `genome_edit_map.h`, `radiSeqSimulator.cpp` | Index the generated reference template once into immutable, oriented slices. Protect its mmap with `mprotect(PROT_READ)` after construction; an RAII owner keeps it mapped until the registry and sequencing tasks are destroyed. Undamaged cells use the same indexed reference. |
| EDIT01 | `genome_edit_map.h`, `mutationfile_handler.h/cpp`, `fastafile_handler.cpp` | Represent each strand as ordered reference slices and shared immutable literal buffers. Deletion removes an interval, insertion splices a literal, inversion reverses and exchanges the two aligned strand slices, balanced translocation exchanges terminal slices, and Del-Ins captures donor sequence before editing. Preserve original resolve-and-apply order, event pairing, insertion bases, and coordinate/truth semantics. |
| EDIT02 | `fastafile_handler.cpp`, `sequencing.cpp`, `sequencing.h` | Finalize record IDs, lengths, GC weights and orientations. Store maps in a per-run registry instead of emitting a full FASTA for each MutaGen cell. Load records directly from that registry; materialize only a required segment after byte-budget admission. Preserve FASTA order, block count, labels and RNG seeds. |
| EDIT03 | `fastafile_handler.cpp`, `radiSeqSimulator.cpp` | `mutation_edit_maps=false` streams the same piece representation to the legacy per-cell FASTA path for debugging or compatibility. The SDD damaged genome builder remains FASTA-based. Storage preflight no longer charges complete MutaGen FASTAs in map mode; output-read estimate uses exact edited record sizes. JSON retains its existing schema and omits genome sequences on normal output. |
| THR01 | `parameter_handler.h/cpp`, `radiSeqSimulator.cpp` | Introduce `total_thread_budget` (0 = compatible worker-count mode). Size RNG state for phase budget and configure OpenMP before reference construction. Explicit budgets include the participating coordinator. Retire idle OpenMP worker pools at the reference/SDD and SDD/ART phase boundaries where supported. |
| THR02 | `sequencing.cpp` | Reuse the same block generator and segment loader for one-thread inline mode, 2–4-thread fused coordinator + ART worker queue, and 5+ full loader/dispatcher/worker/writer pipeline. The fused coordinator submits bounded waves limited by inflight and output capacity, drains them, writes ordered output, and releases context leases. Cancellation and fail-fast checks are retained. |
| OBS01 | `fileio.cpp`, run logs | Report total phase budget, legacy ART worker semantics, map mode and per-cell logical bases/records/pieces. Prior segment-byte and fragment accounting continues. |
| TEST01 | `genome_edit_map_test.cpp`, `test_sequencing.py`, `sequencing_smoke.cpp` | String-oracle randomized tests, backing immutability, orientation/exchange, bounds, GC and streaming; tight queue/window budgets, unordered mate integrity, validation and failures. |
| TEST02 | `tests/integration/benchmark_edit_maps.py`, `test_sdd_compat.py` | Full-process reproducible baseline comparisons; replay all mutation types; positive SDD base damage and backbone break fallback, one and three damaged cells; peak RSS, sampled scratch/thread maxima and wall/CPU times. |

## 2. Runtime model

The reference is the **generated, normalized diploid/haploid template**, not a
new file per mutation. A record in the registry holds an ID and piece table.
Each piece refers to an immutable contiguous reference range (or owned new
bases), plus a direction flag. Aligned complementary strand B is represented
without copying or reversing a chromosome string. The final map is immutable
during sequencing; local edits operate before publication. Record boundaries
and strand orientations are unchanged.

For a reference template with total stored sequence length R, C mutated cells,
E retained pieces and I total inserted literal bases, the retained genome
representation is approximately O(R + E + I), rather than O(C R) on disk.
Reference slices have small per-piece descriptor overhead. This does not mean
that total RSS is limited to R: reference template construction, file-backed
pages, MDA/GC arrays, zlib output buffers and active segment contexts are still
present. The previous byte-budgeted admission applies to materialized
contexts, not the reference mapping. Del-Ins donor bases are also stored in
truth metadata; coarse GC weights currently scan pieces rather than maintain
a prefix index. The piece table currently has a linear scan/split cost per edit
(sparse mutation populations are the target; dense stress is unmeasured).

**Scope limitation:** one generated reference template is still written and
mapped; this is not direct zero-copy use of arbitrary wrapped input FASTA.
ART currently materializes each admitted strand/segment; direct random-access
read generation over pieces is a possible later refinement. SDD events still
use their existing damaged FASTA path; they were not converted to edit maps.
The input FASTA is not modified. Explicit FASTA compatibility mode uses the
new piece builder too; only the archived pre-patch executable is a true
legacy baseline.

## 3. Configuration

```ini
# New map representation, enabled by default
mutation_edit_maps = true

# Opt-in: cap the phase's participating threads INCLUDING coordinator.
# 0 preserves number_of_threads as legacy count of ART workers.
total_thread_budget = 8

# Prior settings are still supported.
number_of_threads = 4
segment_memory_budget_mib = 512
fragments_per_job = 4096
preserve_block_order = true
```

| Budget | ART path | Participant count during ART |
|---:|---|---:|
| 0 | Previous full pipeline | number_of_threads workers + loader + dispatcher + writer + waiting main (idle OpenMP pool may also exist) |
| 1 | Main executes inline | 1 |
| 2–4 | Queued fused coordinator | budget − 1 workers + main |
| 5 or higher | Original full queued pipeline | budget − 4 workers + 3 helpers + waiting main |

Positive budgets override `number_of_threads` for OpenMP/RNG setup and ART
worker sizing; accepted range 0–1024. The default is intentionally opt-in
to avoid silently reducing existing ART worker counts. A positive budget
also controls early OpenMP reference normalization and nested SDD groups.
GCC 10+ / OpenMP 5+ hard pause is used to retire idle pools; some older
runtimes can retain inactive native threads, so the cap is an active-phase
design limit, not a CPU affinity/cgroup limit or a universal OS guarantee.
A positive budget of 16 fits a 16-logical-thread machine; for full pipeline
this means 12 ART workers. Benchmark the setting on the actual hardware.
Small budgets trade some overlap for fewer total threads. `preserve_block_order
=false` permits output reordering within the chosen engine, as previously;
ordered mode remains default.

## 4. Validation

- 45,000 randomized edit operations checked against a materialized string
  oracle; explicit tail exchange, reversed slices, copied literal lifetime,
  GC fractions, bounds, streaming and read-only backing. AddressSanitizer +
  UndefinedBehaviorSanitizer passed for the targeted test (leak detection
  disabled in this sandbox; not full-program sanitization).
- Existing sequencer regression (66 prior checks) plus new thread budget /
  one-credit queue, unordered fused output and cancellation checks: **69 PASS**
  lines. Existing GC, MDA, quality, storage, byte-budget, multinomial and
  statistical checks remain.
- Four saved-mutation replay checks passed; coverage and worker counts do
  not change generated mutation metadata or deterministic ordered FASTQs.
- Explicit forced replay: 7 events covering short insertion, short deletion,
  long deletion, inversion, translocation, intra- and inter-chromosome
  Del-Ins. All four sequencing modes, including nonzero GC bias and MDA,
  had identical parsed JSON, truth rows and compressed FASTQ SHA-256 against
  baseline and FASTA compatibility mode. All five tested positive budgets
  (1, 2, 4, 5, 8) also produced identical hashes and sampled peak native
  threads of 1, 2, 4, 5, 8.
- Positive SDD damage + strand breaks: one and three damaged cells; budget
  1/4/8 each matched the baseline compressed FASTQs with exact fragment
  accounting, and sampled native-thread maxima 1/4/8. This explicitly
  exercises the retained legacy damaged-genome path.
- Full simulator integration (fresh synthetic reference -> mutation generation
  -> NovaSeq PE150 FASTQ -> QC/downsampling + negative control) passed in
  31.48 s, with 76 distinct mutation events across five classes at the
  standard random seed. Forced replay separately covers Del-Ins. Eight
  directly generated gzip FASTQs matched the prior release byte-for-byte.
  Four downsampled gzip files matched decompressed bytes (gzip timestamps
  may differ). The run was simulation-only: BWA-MEM2, samtools, bcftools and
  Delly are not installed in this environment. Full downstream alignment,
  variant calling/sensitivity and GRCh38-scale validation are outstanding.

## 5. Repeated full-process measurements

Linux container (9 visible logical CPUs, GCC 14.2, C++17 -O2, OpenMP, pthread,
zlib). Process timing via monotonic clock, peak RSS via Linux wait4, scratch
FASTA allocated blocks and native threads sampled from /proc/file stats at
15 ms intervals. Three interleaved repetitions per configuration; numbers
below are medians. Both runs include reference construction, mutation
generation, actual read generation and compression, not a synthetic
piece-table microbenchmark. No concurrent benchmark jobs. Scratch values
are sampled peak temporary FASTA allocation; they exclude final FASTQ files
and input reference. RSS is whole process, mmap pages included if resident.

### A. Genome construction / sparse coverage workload

29,899,930 haploid bp synthetic reference, four mutated cells, 0.02x per cell,
15,590 paired fragments total (31,180 reads). Fixed seed 424242.

| Mode | Wall s | Peak RSS MiB | Scratch MiB | Sampled threads |
|---|---:|---:|---:|---:|
| Pre-upgrade, 4 ART workers | 3.206 | 264.02 | 561.68 | 11 |
| Edit maps, 4 ART workers | 0.787 | 158.44 | 115.49 | 11 |
| FASTA compatibility, 4 ART workers | 2.496 | 251.14 | 561.68 | 11 |
| Edit maps, total budget 4 | 0.984 | 158.46 | 115.49 | 4 |
| Edit maps, total budget 8 | 0.756 | 158.46 | 115.49 | 8 |

Map-only change relative to true pre-upgrade baseline: **4.07x faster,
40.0% lower peak RSS, 79.4% lower scratch allocation**. All runs generated
identical fragments, mutation metadata, truth and gzip FASTQ hashes. This
workload intentionally makes genome construction and scratch I/O visible.

### B. Read-generation-dominated workload

2,989,993 haploid bp synthetic reference, two mutated cells, 1x per cell,
38,854 paired fragments (77,708 reads), same seed.

| Mode | Wall s | Peak RSS MiB | Scratch MiB | Sampled threads |
|---|---:|---:|---:|---:|
| Pre-upgrade, 4 ART workers | 0.755 | 35.59 | 33.79 | 11 |
| Edit maps, 4 ART workers | 0.738 | 25.30 | 11.55 | 11 |
| FASTA compatibility, 4 ART workers | 0.722 | 34.22 | 33.79 | 11 |
| Edit maps, total budget 4 | 1.003 | 20.13 | 11.55 | 4 |
| Edit maps, total budget 8 | 0.737 | 24.91 | 11.55 | 8 |

Map-only peak RSS is down ~29%, scratch ~66%; the ~2% wall-time difference
is small on this workload and not a reliable throughput speedup. All outputs
were again identical. Tight budget 4 runs slower with fewer workers but
needs fewer resident context buffers. Do not extrapolate either result to
human-scale high-depth runs without local benchmarking.

## 6. Apply and reproduce

```bash
git status --short
git apply --check ~/Downloads/RadiSeq-reference-edit-map.patch
git apply ~/Downloads/RadiSeq-reference-edit-map.patch
make clean && make -j4
```

Rebuild all objects, because the parameter and metadata class layout has
changed. If using a different Makefile or no Makefile, the validation built
`source/*.cpp` using `g++ -std=c++17 -O2 -fopenmp -pthread -Iinclude` and
linked with `-lz`. Retain a clean baseline binary/data directory before
applying the patch. See `tests/integration/README.md` for executable commands.
Use the same seed, profiles, compiler and config for bitwise comparisons.
No automatic push or branch modification was made to the group repository.

## Follow-up: unified native pool and SDD edit maps

See [native thread pool and SDD edit-map changelog](native-sdd-changelog.md)
for the next incremental patch. The OpenMP and SDD FASTA implementation
described above is now historical: remaining active OpenMP calls are removed,
and reference-backed SDD edits are the default. Prior benchmark figures are
retained as historical measurements, not current estimates.
