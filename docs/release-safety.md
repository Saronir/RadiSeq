# RadiSeq — release safety and reproducibility

**Incremental update after the explicit simulation modes patch (December 19, 2026).**

This update deliberately prioritizes data integrity and compatibility over new scientific features, GPU acceleration, or a GUI. It does not change the three simulation models or intentionally change fixed-seed sampling laws. It is a release candidate, not a declaration that the entire project is production-validated.

## Installation

The SHA-256 implementation uses OpenSSL's maintained EVP interface instead of a home-grown cryptographic implementation. On Ubuntu/Linux Mint:

```sh
sudo apt install build-essential zlib1g-dev libssl-dev
make clean
make -j8
```

`Makefile.native` links `-lcrypto`; OpenMP remains removed. The CI matrix is Linux-only; macOS and other filesystems require separate verification. `make` and the positional parameter-file CLI are unchanged.

## 1. Transactional output

All simulation results (WGS/INDUCE FASTQ, mutation truth JSON/text, DSB CSV, summary) are written to a private `.radiseq-stage-XXXXXX` directory underneath the selected output directory. Scratch files live under that run's private `temp` directory. An exclusive `.radiseq.lock` directory prevents concurrent cooperating runs from using the same final output. Its `owner.txt` records the PID. An existing legacy `output/temp` is still refused and never deleted.

FASTQ writers independently create private partial files, check both write and close, and publish each completed file using a no-replace hard link. This protects direct use of the sequencing API as well as the main program. The run transaction validates all staged output names, rejects existing destination names, synchronizes regular output files with `fsync`, publishes each with a no-replace hard link, synchronizes the destination directory, and publishes `simulation_manifest.json` last. The destination directory is synchronized again. No FASTQ data copy is required for publication. The final output directory remains exactly the one requested by the user.

RAII cleanup removes only the run-owned staging area, its lock, and on failure links that still point to the corresponding staged files. It never recursively deletes the user-selected output directory. Legacy file-I/O errors now throw exceptions rather than bypassing destructors via `exit`. SIGINT/SIGTERM use a lock-free atomic cancellation flag; ordinary code checks it at work boundaries, while hashing, during WGS generation and FASTQ writes, and before publication. No filesystem operations occur inside a signal handler. Long blocking system calls or genome construction may delay cancellation. A controlled failure cannot produce a success manifest.

A finished output directory contains, for example:

```text
output/
  CELL_0_R1.fastq.gz
  CELL_0_R2.fastq.gz
  Mutated_cell_1_mutations.json
  mutations.txt
  Run_summary_report.txt
  simulation_manifest.json
```

A completed directory is intentionally not reusable. Existing files with conflicting output names cause refusal, even if the directory has no manifest. Unrelated files remain untouched. An output filename prefix cannot contain path separators. `make_summary_report=False` suppresses the human-readable summary but not the completion manifest.

### Crash recovery and limitations

This is a process-level transaction with per-file atomic no-replace publication and a final completion marker, **not** a single atomic directory replacement or a database. A forced SIGKILL, hardware failure or machine crash can leave a lock, staging directory, or some final hard links without a completion manifest. Do not use outputs without the marker as a completed run. Do not automatically remove a lock: check `owner.txt`, the PID, process start time, and any other users of the directory, and inspect the staged files. Prefer a fresh output directory and quarantine incomplete results. No automatic resume is implemented. The transaction requires a filesystem supporting hard links and file/directory synchronization. Power-loss behavior ultimately depends on the filesystem/storage device. A persistent INDUCE cache is deliberately separate from the run transaction; a validated cache can survive a failed simulation.

## 2. Reference identity, mutation replay, and INDUCE caches

Every sequence-generating run inspects the input FASTA using a bounded-memory streaming SHA-256/metadata pass. The identity records the raw-file digest, schema version, chromosome mapping, singleton count, source record count and ordered biological chromosome copies with source identifiers, source indices, and lengths. The resulting reference template lengths are independently checked. For a legacy SDD, the chromosome names themselves are not available as authoritative IDs in the size header: matching order is inferred from the existing RadiSeq length/mapping convention. Equal-length chromosome swaps cannot be proven from lengths alone. Use the intended ordered reference and model. Explicit FASTA-derived modes consume all records.

Mutation JSON now embeds `reference_identity`. New replay files with a mismatching identity are always rejected before applying mutation coordinates. Raw-file SHA-256 deliberately distinguishes byte-level changes, including case, FASTA headers and line wrapping; identical biological sequences in differently formatted files need not have the same digest. For old replay files with no identity, the default is backward-compatible with a conspicuous warning. Set:

```ini
require_reference_identity = True
```

to reject all unbound replay files. Do not retroactively attach a reference identity to old truth unless the original reference can be independently established. A replay accepted under the legacy exception produces a new truth file associated with the reference actually used for that replay, not proof of the older run's original reference. Preserve the original JSON.

Persistent INDUCE-seq caches require both files:

```text
my_reference_cache.fa
my_reference_cache.fa.radiseq.json
```

The sidecar binds the source reference identity and cache SHA-256. Cache contents are checked on reuse; if the source FASTA is present, its identity must also match. If the source is unavailable, a valid bound cache is permitted with a warning, not independently re-verified against the missing source. The cached layout and sequence lengths are checked against the identity and SDD. A malformed, modified, mismatched or unbound cache is rejected. Old caches should be rebuilt by specifying a **new cache path** (not overwriting or deleting the old file automatically). A temporary cache is built within the transaction and requires no persistent sidecar. A checksum protects against accidental corruption or reference mixups, not a malicious actor who can alter both cache and sidecar. Treat all input files as immutable during simulation.

The extra streaming reference scan and checksums add I/O and computation, and durable output adds sync cost. No full GRCh38 timing for this release-safety patch is claimed. Earlier performance results are not automatically transferable to this build.

## 3. SDD chromosome validation

```ini
# Existing default: apply percentage to each chromosome, not just the total.
sdd_reference_length_policy = tolerance
acceptable_difference_in_seq_length_percent = 10

# Recommended for exact model/reference pairs such as canonical GRCh38:
# sdd_reference_length_policy = exact
```

`tolerance` preserves the existing default percentage allowance, but checks every chromosome separately. This catches mismatched lengths that cancel in the genome-wide sum. Extra trailing FASTA records are allowed only for the legacy SDD tolerance path and are explicitly warned about; the expected leading records are selected by order. `exact` requires the expected count of source FASTA records and identical per-copy lengths. Both policies reject any simulated damage site outside its corresponding actual reference chromosome. Coordinates are never silently rescaled, shifted onto adjacent chromosomes or dropped because a reference is shorter. A backbone break at the terminal chromosome boundary remains a no-op (not a biological internal bond). INDUCE truth-only runs use SDD coordinates without requiring a reference and cannot check them against a missing FASTA. The existing SDD parser still checks model bounds and matching layouts across merged SDDs. Tolerance is not proof that a reference is scientifically compatible; model authors must confirm the mapping.

## 4. Upstream compatibility and plain FASTQ

```ini
compress_output = False
```

Plain FASTQ works in single/bulk WGS, single/paired-end, and INDUCE-seq. Default output remains gzip and the existing `gzip_compression_level` controls gzip only. File naming and the human-readable summary follow the chosen format. Decompressed gzip and plain WGS outputs are byte-identical at fixed settings in the integration test.

On December 19, 2026, the GitHub compare endpoint reported KildeaLab `main` identical to the pinned integration revision [`a1a7cfc`](https://github.com/kildealab/RadiSeq/commit/a1a7cfcce632ef1973bc143bc118b1be573a246e). The active parameter name comparisons (excluding comments) and the two bundled default files were inspected against [upstream parameter handler](https://github.com/kildealab/RadiSeq/blob/a1a7cfcce632ef1973bc143bc118b1be573a246e/source/parameter_handler.cpp), [WGS defaults](https://github.com/kildealab/RadiSeq/blob/a1a7cfcce632ef1973bc143bc118b1be573a246e/radiSeqData/NGSDefaultParameters.txt), and [INDUCE defaults](https://github.com/kildealab/RadiSeq/blob/a1a7cfcce632ef1973bc143bc118b1be573a246e/radiSeqData/InduceSeqDefaultParameters.txt). Every active upstream parameter name is represented in the new parser, and the shared defaults match. This is a registry comparison, not proof of behavioral equivalence for all values. In particular, historical accepted settings such as `maximum_errors_in_reads` and `max_fraction_unknown_bases_in_reads` require a separate semantic review because the legacy validation/usage is partly disabled. The new reference/cache/output safety rules are intentional compatibility changes.

The remote comparison reported Saronir `main` 18 commits ahead and 28 behind KildeaLab `main`, merge base `ded1d5c715ea3139d9bb1a3146c4b134bb8aeb37`. Unpushed local patches are not included in that comparison. Nothing was pushed or merged during this update. The source tested here is reconstructed from the prior explicit-mode snapshot; do not force-push or replace upstream wholesale.

## 5. Provenance manifest

`simulation_manifest.json` is always emitted on success, even without the text summary. It contains:

- Schema version, completion status, build label and executable SHA-256 when resolvable.
- Resolved mode description, requested and effective seed, population/cell counts, protocol/compression and key sequencing settings.
- Last accepted parameter assignments after default/user/INDUCE overlays. These assignments are input values, not a complete serialized copy of every normalized internal setting.
- SHA-256 digests and paths for the main/default parameter files, SDD, dose files, mutation replay JSON, applicable read-quality profiles, fragment distributions and INDUCE settings.
- Reference identity and ordered model chromosome lengths (reference identity is null in INDUCE truth-only mode).
- Selected biological IDs, aligned read counts (zero for bulk cells with no allocation), elapsed time, native peak RSS and its unit, output file names and sizes.

The run identifier is an executable hash, not a reliable Git commit ID for an uncommitted build. Archive the source commit, compiler/build flags, input files, manifest and outputs together for publication. Output FASTQ hashes are not computed automatically to avoid another full read of very large sequencing outputs. Absolute coverage calculations remain in the existing run summary/validation; the manifest records requested coverage and achieved read counts, not an independently measured aligned depth.

`random_seed = 0` now resolves once to a nonzero positive seed and uses it across stochastic phases. The manifest records both the requested and effective value. To replay an automatically seeded run, specify the effective seed and all original settings. Fixed positive seeds retain the same RNG initialization. Byte-level replay also depends on the reference, binary, output-order option and sequencing settings.

## 6. Tests and merge gates

```sh
make test
make integration-modes
make integration-replay
make integration-induce
make integration-safety
make integration-simulation INTEGRATION_ARGS='--coverage 1 --low-coverage 0.1 --threads 4'
```

The release-safety suite includes independent SHA-256 comparison, plain/gzip parity, completed output rerun refusal, collision/lock/prefix protection, same-length wrong-reference replay, legacy strict/warning cases, equal-total unequal-chromosome validation, out-of-reference lesions, file-size limit failure, SIGTERM rollback, cache-only reuse, wrong-source/corrupt/unbound cache rejection, and replay of an automatically selected seed. All fixtures are created in a Python-owned temporary directory. Existing tests exercise statistical distributions, native worker budgets, edit-map invariants, MutaGen truth and replay, INDUCE-seq coordinate/fragment oracles, and synthetic simulation controls.

GitHub Actions is configured for GCC, Clang, ASan+UBSan and TSan on Linux. It builds from scratch and runs synthetic tests; no full human reference or patient data is required. The workflow is unrun on GitHub until pushed. For local sanitizer runs use separate source/build directories and run `make clean` first; do not mix sanitized and normal objects. The `integration-test` target is the external bioinformatics gate, using `tests/integration/environment.yml` with bwa-mem2, samtools, bcftools and Delly. The simulation-only run does not establish variant-caller sensitivity or precision.

```sh
conda env create -f tests/integration/environment.yml
conda activate radiseq-integration
make integration-test INTEGRATION_ARGS='--coverage 10 --low-coverage 1 --threads 8'
```

Full GRCh38 WGS and INDUCE runs with the new identity checks, external caller integration, an actual KildeaLab merge rehearsal, and clean CI are still gates before merging. GUI, GPU and combined SDD/MutaGen remain out of scope.

## 7. Manual review map

| Priority | File / symbol | Invariant to verify |
|---|---|---|
| P0 | [`source/run_integrity.cpp`](../source/run_integrity.cpp), `RunTransaction` | Only run-owned paths removed; no existing file overwritten; marker published last; cancellation/rollback/sync ordering |
| P0 | Same file, `reference_identity`, `validate_reference_lengths`, `validate_damage_bounds` | Streaming digest of raw bytes; model and copy order; exact/tolerance policy; no dropped out-of-reference sites |
| P0 | [`source/induce_seq.cpp`](../source/induce_seq.cpp), `Ref` and `Cell` | Sidecar/source/cache identity; safe cache publication; reference-local DSB coordinates; truth-only handling |
| P0 | [`source/fastafile_handler.cpp`](../source/fastafile_handler.cpp), `buildMutatedCellGenome_from_MM`, `write_metadata_without_genome_sequences` | Replay rejects wrong reference; identity copied into truth without materializing chromosomes |
| P0 | [`source/radiSeqSimulator.cpp`](../source/radiSeqSimulator.cpp), `main` | Lifetime of reference and pool; transaction dispatch, staged output path, preflight hashes, commit after checked output close |
| P1 | [`source/sequencing.cpp`](../source/sequencing.cpp), `FastqWriter`, `sequence_cell`, single/bulk entrypoints | Partial-file ownership, queue cancellation, gzip/plain parity, zero-allocation read-count reporting |
| P1 | [`source/fileio.cpp`](../source/fileio.cpp) | Failures throw and allow RAII; summary names actual format and final directory |
| P1 | [`source/parameter_handler.cpp`](../source/parameter_handler.cpp) | Legacy parameter precedence, strict policy validation, stable positive-seed streams |
| P1 | [`source/mutationfile_handler.cpp`](../source/mutationfile_handler.cpp) and [`include/mutationfile_handler.h`](../include/mutationfile_handler.h) | JSON schema backward compatibility |
| P1 | [`tests/integration/test_release_safety.py`](../tests/integration/test_release_safety.py) | Negative cases, unchanged sentinels, independent digest and fixed-seed checks |
| P2 | [`Makefile.native`](../Makefile.native), [CI workflow](../.github/workflows/ci.yml) | Correct crypto dependency and isolated sanitizer builds |

Do not treat benchmark speedups as a substitute for reviewing these changes. Review scientific correctness and transaction invariants separately from performance.
