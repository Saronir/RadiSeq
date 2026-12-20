# RadiSeq fresh-run integration test

This test exercises the queue-based RadiSeq engine and MutaGen on Linux. It creates its own 24-contig random synthetic haploid FASTA (~2.99 Mbp), matched zero-damage SDD header (46 chromosome copies), parameters, MutaGen truth and paired-end reads using the **local** `RadiSeq` binary. No FASTQs, reference indexes, or caller outputs are shipped. The previously exercised BWA-MEM2/BCFtools/Delly pipeline and the cell-scoped coordinate correction in the truth evaluator are bundled under `pipeline/`.

## Install and run

Run from the repository root (the root Makefile already includes the integration targets):

```bash
conda env create -f tests/integration/environment.yml
conda activate radiseq-integration
make -j"$(nproc)"
make test
make integration-test
```

If your previous bioinformatics environment already has the tools, use it instead. Python 3.11+ is required. BCFtools must support `mpileup --indel-size`, and Delly must support `sr`. The native build requires a C++17 compiler, GNU Make, pthread and zlib development headers; OpenMP is no longer required. Generated integration results are ignored by Git. Dependencies are not installed automatically.

```bash
make integration-test INTEGRATION_ARGS='--threads 8 --cells 2 --out integration-results/first-run'
# Or directly:
python3 tests/integration/run.py --threads 8 --out integration-results/second-run
# Simulation-only smoke test (does not certify downstream integration):
make integration-simulation INTEGRATION_ARGS='--threads 4'
```

Each run requires a new output directory, created automatically if `--out` is omitted. Never use `--out` to point to an existing directory. The tool stops early if external programs are missing, rather than silently skipping them. `--help` lists additional options. Choose a data directory with `--data-dir` and an alternate executable with `--radiseq` if needed. Default builds use the repository's `radiSeqData/` and `RadiSeq`. Avoid spaces in RadiSeq data paths.

## Experiment and checks

| Dataset | How generated | Nominal RadiSeq depth/cell |
|---|---|---:|
| mutated_high | Fresh MutaGen and local RadiSeq simulation (2 cells) | 10x |
| matched_low | Independent seeded pair-preserving subsample of mutated_high | 1x |
| negative_control | Separate fresh local RadiSeq simulation, both mutation rates zero | 10x |

Default short-indel Poisson mean 20/cell (1–10 bp); SV mean 12/cell with all four SV categories enabled. These are enriched artificial mutations, **not a calibrated radiation dose**. Reference and subsampling are seeded. In the hardening follow-up, active serial MutaGen helpers also use a dedicated seeded stream; fixed-seed metadata and truth are checked by `integration-replay`. Matched low depth avoids confounding truth between depths, but does not independently exercise the simulator at 1x. Set `--no-control` only for a faster positive-control test. The 10x diploid coverage convention corresponds to about 20 sequenced bases per haploid reference base before alignment.

Each simulation must complete, emit all expected paired FASTQs, produce a valid truth table (or a verified no-mutation report for the negative control) and sample mapping, and yield nonempty short-indel and SV truth for the positive control. FASTQ QC checks length, alphabet, Phred+33 range, unique IDs per sample, synchronized mates, gzip integrity, and read totals within 20% of nominal diploid coverage. Low-depth subsampling verifies its fraction and copies the exact same truth file. The complete run builds indexes, aligns all cells with BWA-MEM2, sorts/indexes BAMs, merges read-group-labelled BAMs, calls indels using bcftools and SVs using Delly, creates IGV assets, and evaluates all four support tiers. BAMs must pass `samtools quickcheck` and have at least 90% primary mapping rate. Default smoke thresholds for high-depth **one_read** union metrics are 5% short-indel and 1% SV sensitivity; they are deliberately permissive provisional checks (not scientific acceptance criteria). Override with `--min-indel-sensitivity` and `--min-sv-sensitivity` (fractions 0–1). Low-depth and negative-control metrics are descriptive, not gated on precision or sensitivity. Negative control uses a header-only truth table after verifying zero truth events; sensitivity is undefined, and all predicted clusters are false positives. Manta is not run.

## Outputs

```
integration-results/<run>/
  reference.fa                  # freshly generated; indexes added by pipeline
  zero_damage.sdd
  report.json                   # status, Git state, binary/reference hashes, tool versions, QC, metrics
  mutated_high/
    parameters.txt
    radiseq.log
    fastq/                      # FASTQs, truth, summary, cell mapping, mutation JSONs
  matched_low/                  # paired subsample, same truth and cell mapping
  negative_control/             # separately simulated FASTQs and empty truth
  results/<dataset>/
    pipeline.log
    cohort/
    indels/
    sv/
    truth_metrics/<tier>/        # overall_metrics.csv, per-event and cluster tables
```

The report distinguishes `INTEGRATION_PASS`, `SIMULATION_ONLY_PASS`, `FAIL` and interrupted `RUNNING`. On a failed stage read the corresponding log; no subsequent stages are run. Threshold failures are recorded as failures. The full evaluation is cohort-level, not per-cell genotype accuracy; it uses breakpoint/length tolerances and prediction-cluster precision, not strict allele equivalence. Del-Ins may be represented by only one component by a caller, and complex sequential translocations can still require improved liftover. Do not interpret a smoke pass as biological or clinical validation. Generated files can exceed hundreds of MB; do not commit them. Retain the report and configuration for comparing commits.

## Hardening regression and resource comparison

See [hardening changelog](../../docs/hardening-changelog.md) for the exact changes, parameter controls, compatibility notes and benchmark limits. Run `make integration-replay` (or `python3 tests/integration/test_mutation_replay.py`) to verify mutation metadata, coverage invariance and JSON replay. `benchmark_resources.py --help` describes an optional two-build memory and wall-time comparison. Set `input_mutations_path = none` to generate random mutations; a nonexistent dummy file is no longer accepted.

### Shared reference and total thread budget regression

Build the pre-upgrade revision and the current revision independently (clean
builds), and retain both binaries and their matching `radiSeqData` directories.
From the current checkout:

```bash
g++ -std=c++17 -O2 -Iinclude tests/genome_edit_map_test.cpp -o /tmp/radiseq_edit_map_test
/tmp/radiseq_edit_map_test
python3 tests/integration/benchmark_edit_maps.py \
  --baseline /path/to/old/RadiSeq --baseline-data /path/to/old/radiSeqData \
  --candidate ./RadiSeq --data-dir ./radiSeqData --out /tmp/radiseq-edit-benchmark
python3 tests/integration/test_sdd_compat.py \
  --baseline /path/to/old/RadiSeq --baseline-data /path/to/old/radiSeqData
```

The benchmark checks seven explicitly replayed mutation events (all six
classes), single/bulk and SE/PE mode, MDA/GC, exact gzip output hashes and
mutation truth against the old binary and FASTA compatibility mode. It then
runs interleaved repeated full simulator workloads, measuring whole-process
peak RSS and CPU time via Linux `wait4`, and sampling scratch FASTA files and
native thread count every 15 ms. `--scale`, `--cells`, `--coverage` and
`--repeats` control the workload. The scratch and native-thread maxima are
sampled, not hard OS-level measurements. Run without competing jobs for
performance comparisons. External variant callers are not needed for these
checks; run the complete integration target separately for caller validation.

### Native worker pool and SDD edit-map regression (roadmap 9)

Use a **clean no-OpenMP build**. A standalone Makefile is supplied so that an
existing branch-specific Makefile does not need to be overwritten:

```bash
make -f Makefile.native clean
make -f Makefile.native -j4
ldd RadiSeq                # no libgomp or libomp
```

Build the SDD oracle/pool test against the compiled native objects:

```bash
g++ -std=c++17 -O2 -pthread -Iinclude tests/sdd_edit_map_test.cpp \
  $(find objects-native -name '*.o' ! -name radiSeqSimulator.o) -lz -o /tmp/sdd_edit_map_test
/tmp/sdd_edit_map_test
python3 tests/integration/test_sdd_compat.py \
  --baseline /path/to/stage78/RadiSeq --baseline-data /path/to/stage78/radiSeqData
python3 tests/integration/benchmark_sdd_edit_maps.py \
  --baseline /path/to/stage78/RadiSeq --baseline-data /path/to/stage78/radiSeqData \
  --out /tmp/radiseq-sdd-benchmark
```

The positive SDD benchmark uses base damage only for an exactly equivalent
comparison: the pre-upgrade strand-break algorithm could omit terminal
segments and used an incorrect reverse-strand split offset. The corrected
break path is instead tested against an independent materialized sequence
oracle, invariant total bases, and exact hash equality between the current
map and compatibility-FASTA backends and different thread budgets.


## INDUCE-seq integration and performance

Build RadiSeq and run `make integration-induce` for independent expected DSB coordinates,
fragment geometry, read orientations, both diploid chromosome orders, quality encoding,
cache and no-read modes, SSB filtering, empirical sampling and fixed-seed reproducibility.
No bioinformatics dependencies are needed for this direct sequence/coordinate oracle.

To compare with the KildeaLab build (revision
`a1a7cfcce632ef1973bc143bc118b1be573a246e`), run:

```bash
make integration-induce INDUCE_ARGS="--upstream /path/to/upstream/RadiSeq --upstream-data /path/to/upstream/radiSeqData"
python3 tests/integration/benchmark_induce_seq.py \
    --upstream /path/to/upstream/RadiSeq \
    --upstream-data /path/to/upstream/radiSeqData \
    --out induce-bench-144M --scale 4000 --dsbs 10000 --cells 4 --threads 4 --repeats 3
```

The benchmark uses Linux `wait4` peak RSS and CPU, and samples scratch/native threads;
validates DSB and captured-fragment truth plus read-sequence hashes for every run.
It is intentionally controlled (one nonzero fragment-length bin, capture probability 1,
no indels, isolated DSBs in chromosome 1) to avoid conflating scientific fixes and RNG
differences with resource usage. See [INDUCE-seq changelog](../../docs/induce-seq-changelog.md).
