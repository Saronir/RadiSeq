# Sequencer consolidation — review notes

**Historical baseline:** see [queue-engine hardening changelog](hardening-changelog.md) for the subsequent corrections, current defaults and tests. The retry and reproducibility limitations below describe the earlier revision.

Base: current live source, verified against the affected files on `Saronir/RadiSeq:MutaGen` at `bdd4e825de56152b463a5f13ef6b308c6989c126`.

## Architecture

`single_cell_sequencing` and `bulk_cell_sequencing` remain the public entry points. Both use the internal `SequencingEngine` in `source/sequencing.cpp`. All four modes share a bounded producer–consumer pipeline: a FASTA loader prepares immutable segment contexts, a dispatcher queues indexed blocks (up to 4096 fragments each), ART workers generate reads, and one ordered writer streams gzip output. A credit queue limits outstanding blocks, including completed blocks awaiting ordered output. Single-cell and bulk coverage allocation remain separate. The existing `BoundedQueue` is retained; the former paired-end-only pipeline and obsolete ART segment implementation are removed. ART retains shared profile/configuration state; independent sequencing runs must not execute concurrently in one process.

## Changes and compatibility

- Removed inactive probability-vector indel implementation and commented-out legacy ART code. The upgraded direct binomial sampler is shared throughout. Indel sites now use distinct uniform alignment columns rather than rounded random positions; impossible insertion/deletion combinations terminate after bounded attempts with a cap. Balanced fallback is used when a template would not fit. This changes the detailed sampling distribution in edge cases.
- Preserved built-in Illumina profiles, custom profiles, empirical or beta fragment distributions, the triangular GC bias function and MDA primer/amplicon concept. GC start sampling now accounts for the number of legal start positions in a partial bin; MDA uses cumulative primer weights and falls back to a valid GC-weighted start if needed. This is a numerical correction, not a claim that the biological model has been validated.
- Paired-end orientation weights retain the original FR/RF/FF behavior. The original implementation did not separately generate RR in the third category; this refactor does not add it. Chimeric-read behavior remains an approximate reverse-complement model.
- All parallel draws in the sequencing engine use per-worker RNG storage, reseeded from deterministic block identifiers. Ordered writes and block-local streams give reproducible sequencing output for the tested 1- and 4-worker runs on prepared FASTAs. Bitwise agreement with legacy results, other builds or upstream mutation simulations is not promised.
- Read names now include record indices and, in bulk mode, cell indices. Paired names match after removing `/1` or `/2`. FASTQ filenames and parameter keys remain unchanged. FASTQ scores now use the correct Phred+33 offset; this intentionally changes downstream base-quality interpretation relative to old +32 output.
- Single-cell coverage convention remains total coverage divided among cells and both stored strands; each segment's read count is truncated, then rounded up to a complete pair when required. Bulk targets use rounded total reads and truncate an odd paired target to a complete pair. Bulk still samples random cell chunks and weighted FASTA records, but samples in whole-fragment chunks from eligible cells; exact chunk statistics and random stream differ from the old algorithm.
- Counts use 64-bit integers; actual counts are reported for both single and bulk. Bounded retries can produce fewer reads than requested: warnings identify affected segments. Failed attempts are not silently reallocated across chromosomes. Empty gzip output is valid. Invalid quality profiles are rejected; single-end custom profiles no longer require R2.
- The CLI now catches standard exceptions and enables mutation generation when either structural-variant or independent short-indel frequency is positive. Previously uninitialized mutation parameters have explicit defaults. Existing Del-Ins and short-indel generation implementations are retained. Mutation physics and SDD damage physics are outside the refactor scope.

## Build and verify

Requires a C++17 compiler, OpenMP, zlib development headers, GNU Make, and Python 3 for regression tests.

```sh
make clean
make -j4
make test
```

The tests directly exercise prepared toy FASTAs independently of upstream genome mutation/damage generation. They check all four modes with 1 and 4 threads, MDA, high indel rates, all bundled profiles at their advertised read lengths, fixed-seed replay, empty FASTA headers, empty gzip output, empirical fragment distribution, exact quality encoding, and malformed quality-profile rejection. 29 test scenarios passed (including four multi-block queue/replay tests) on Linux with GCC 14. Both executables compiled; pre-existing warnings remain in other source files.

The sequencing tests isolate prepared FASTAs from upstream damage and mutation generation. The earlier bundled example from the original archive failed during structural mutation generation; the live mutation-enabled workflow has not been fully validated. No human whole-genome benchmark, alignment/calling comparison, or biological distribution equivalence test has been conducted. Before merging, compare coverage, GC profile, insert-size/orientation and error statistics on representative group datasets, and benchmark runtime and memory. Revalidate downstream results that depended on the old FASTQ quality offset.

## Merge guidance

Apply the accompanying source patch to a branch of the matching group checkout; do not overwrite the repository with a new Git history or commit compiled executables and generated outputs. Review the diff and run tests before opening a pull request. The clean source ZIP excludes original generated datasets, indexes and binaries; use the patch to preserve all existing repository files.
