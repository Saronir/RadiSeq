# INDUCE-seq integration — 2026-12-19

## Scope and provenance

Incremental patch against Saronir/RadiSeq main at
`db26d88ddf83600fd5f8157d6c7ba8b0ba44b924`. The protocol was ported from
KildeaLab/RadiSeq `a1a7cfcce632ef1973bc143bc118b1be573a246e`. This is the
next step after the sequencer queues, byte budgets, multinomial allocation,
immutable reference/mutation/SDD edit maps and native worker-pool upgrades.
The existing WGS/MutaGen paths remain the defaults. No remote branch or PR
was changed. Other upstream changes and Git ancestry still need reconciliation
before the consolidated group PR.

## Changes

- Port the upstream SDD DSB clustering/blunting, fragment length and overlap
  model, flat and length-dependent capture, optional SSB filtering, strand-aware
  base lesion masking and P7 adapter read-through.
- Reuse the validated chromosome-local, per-exposure SDD parser (including merged
  SDD files and deterministic actual-dose thinning). INDUCE works directly
  from strand-damage sites rather than constructing fully fragmented genomes.
- Reuse the native worker pool. Independent per-exposure RNG streams are
  deterministic with a nonzero seed at budgets 1, 2, 4 and 8. Work is batched
  by exposure, with no nested OpenMP teams, no whole-run read buffers and no
  shared output writer lock. Individual-exposure damage/fragment metadata
  grows with the number of damage sites; a single huge exposure cannot yet
  parallelize its read generation across workers.
- Build one shared forward-only immutable normalized FASTA mapping. Strip
  line breaks, normalize lowercase/ambiguous bases and validate cached records.
  Materialize at most twice read length from each strand using the shared
  immutable sequence view. Cache publish uses a completed temporary file and
  an atomic hard link (rather than overwriting existing caches).
- Use the existing ART quality/error model for anchored reads, with Phred+33,
  variable-length adapter read-through and gzip/plain streaming. Publish
  individual files after checked close; an interrupted run may retain completed
  cell outputs, so use a fresh output directory when retrying.
- Add bundled upstream fragment and probability data; parse the upstream
  INDUCE options; support an optional custom overlay with explicit precedence.
- Add integrated deterministic and empirical tests, a reproducible benchmark,
  README example and build target. No generated reads or references committed.

## Intentional differences from original upstream

1. **CDF ties:** upstream stores floating cumulative probabilities as map
   keys; zero-weight bins can overwrite the last positive bin. A synthetic
   distribution with only a 110 bp peak (10 bp P5) returned 101 bp inserts
   upstream but correctly returns 100 bp here. Sampling uses double-precision
   cumulative masses and an upper bound that skips zero-probability bins.
2. **Reference and strand coordinates:** all damage sites remain local to their
   SDD chromosome until mapped to actual reference lengths. No cross-chromosome
   clusters, terminal backbone bonds, or preceding-FASTA-newline offset errors.
   Blunted-end CSV columns retain upstream's coordinate convention: 1-based
   local and cumulative positions, zero-based chromosome index.
3. **Quality and RNG:** FASTQ uses standard Phred+33 rather than upstream's +32.
   RNG streams and capped ART indel generation are from the optimized engine,
   so stochastic simulations are not guaranteed bytewise identical to upstream.
   The supported deterministic benchmark compares truth and sequences, not
   upstream quality bytes. Real quality/error and empirical profiles were
   exercised for valid output, not statistically calibrated against upstream.
4. **Mode and configuration:** single-end only in INDUCE. WGS remains gzip-only
   in this branch; upstream's general uncompressed WGS option is not ported.
   MutaGen settings (nonzero mutation count, mutation frequencies or replay JSON)
   are rejected in INDUCE. WGS coverage/MDA/GC knobs and WGS queue capacities
   do not determine DSB capture. INDUCE outputs up to the requested number of
   damaged SDD exposures; does not manufacture undamaged pseudo-exposures.
5. **Reference reuse:** a persistent cache is assumed authoritative for the
   chosen reference and SDD chromosome ordering, and checked for layout,
   alphabet, record count and total length tolerance. Use a separate cache
   path for a different reference/order; no reference-content checksum is
   stored. Coordinate-only mode uses SDD lengths, while read-generation mode
   uses actual reference lengths.
6. **Thread budget:** `total_thread_budget` includes the coordinator; if zero,
   INDUCE interprets `number_of_threads` as the total thread budget, including
   the coordinator (the legacy WGS interpretation is unchanged).

## Configuration

Set `induce_seq = True` in the main parameters. Effective precedence:
NGS defaults < INDUCE defaults < explicit main-file keys < optional custom
INDUCE parameter file. Use `""` or `none` for optional paths. Relative paths
are resolved relative to the process working directory, as with existing inputs.

| Parameter | Default | Meaning |
|---|---|---|
| induce_seq | False | Enable the alternative sequencing mode |
| induce_seq_parameters_path | empty | Optional INDUCE config overlay |
| DSB_threshold_in_bp | 10 | Opposite-strand break proximity |
| dsb_end_fragment_size_distribution_path | default | Fragment length PMF, including P5 |
| probability_of_sequencing_path | default | Length-dependent capture table; alias induce_seq_probability_of_sequencing_path |
| probability_of_sequencing_multiplier | 0.2 | Flat capture survival fraction |
| remove_strands_with_SSBs | True | Remove captured strands with SSB |
| P5_adapter_length | 58 | Excluded from DNA insert |
| P7_adapter_sequence | bundled | Adapter read-through, I denotes random index base |
| maximum_overlap_fragment_generation | 0.3 | Retain/shorten versus drop overlapping fragments |
| generate_reads | True | False skips FASTA and quality profile entirely |
| output_dsbs | False | Emit DSB end CSV per exposure |
| output_sequenced_dsbs | False | Emit captured fragment CSV per exposure |
| compress_output | True | Gzip or plain INDUCE FASTQ |
| induce_seq_genome_fasta_path | empty | Reusable forward normalized reference cache |

For gzip, `gzip_compression_level` applies (default 3 in the optimized
engine; comparison uses level 6 for equal compression settings).

## Validation

`make all test` passed sequencing smoke tests, randomized genome edit
maps (45,000 operations), randomized SDD maps (2,000 cases), native pool and SDD
parser tests. `make integration-replay` passed mutation replay and seed
reproducibility. SDD compatibility tests against the prior pre-pool baseline
passed SE/PE single/bulk parity where legacy coordinates were valid, corrected
break conservation, deterministic merged SDD and dose thinning, worker-error
propagation. The WGS integration simulation-only workflow returned
`SIMULATION_ONLY_PASS` for mutated-high, matched-low and negative-control datasets.
The INDUCE test suite passed:

- Fixed-seed FASTQ/CSV byte equality across thread budgets 1/2/4/8.
- Exact independent coordinates and sequence orientation on three chromosomes;
  both supported diploid copy orders; correct Phred+33.
- Original upstream DSB end/capture-start/count/strand parity; intentional CDF
  and later-chromosome reference-offset fixes independently checked.
- No-read mode without genome or profile, plain/gzip equivalence, persistent
  cache reuse without original FASTA, invalid/malformed input rejection.
- Zero retention, adapter read-through, SSB filtering, base lesion masking,
  chromosome boundary and dual-adapter overlap rejection.
- Merged opposite-strand particle SDDs and expected-zero/actual-positive dose removal.
- Bundled empirical fragment and retention distributions, built-in HiSeqX
  profile, nonzero sequencing-indel rates.

Run locally:

```bash
make clean && make -j4
make test
make integration-induce
make integration-replay
make integration-simulation
```

The full external BWA-MEM2 / samtools / bcftools / Delly pipeline needs those
dependencies; the INDUCE positive tests instead use exact sequence and
coordinate oracles. No full GRCh38, biological ground-truth calibration or
external INDUCE-seq DSB caller validation has yet been performed.

## Controlled INDUCE-seq benchmark

Pinned upstream default O3/OpenMP build vs candidate default O2/native
C++17 build; same synthetic inputs, 4 total threads, 4 exposures, 150 bp
single-end reads, deterministic single 200 bp insert length, retention 1,
no indels, synthetic Q79. Nonoverlapping DSBs on chromosome 1 to avoid
upstream reference-offset differences. Three alternating serial runs per
version, medians. Reference cache rebuilt within each run, no permanent
cache reused; OS filesystem cache not explicitly dropped. Wall and CPU via
wait4/time, peak RSS via wait4, scratch and threads sampled at 10 ms.
All runs passed exact DSB CSV, captured-fragment CSV and read-sequence hash
comparison.

| Reference | DSBs/cell | Total reads | Wall upstream → new | Peak RSS upstream → new | Temp bytes upstream → new | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| 36 Mbp | 5,000 | 40,000 | 0.754 → 0.616 s | 119.8 → 41.5 MiB | 69.5 → 34.3 MiB | 1.22x |
| 144 Mbp | 10,000 | 80,000 | 2.053 → 1.421 s | 471.4 → 148.2 MiB | 278.1 → 137.3 MiB | 1.45x |

RSS reductions: **65.3%** and **68.6%**. Scratch allocation reductions:
**50.6%** at both sizes. CPU time reductions: 34.7% and 33.6%. Peak
sampled native thread count was 4 in both builds. This is *not* a
full human-reference benchmark or a sequencing-throughput extrapolation;
the modest read counts and small synthetic genome emphasize reference
preparation and sparse DSB processing. One-exposure very large DSB sets
remain a future optimization target.

Reproduce:

```bash
python3 tests/integration/benchmark_induce_seq.py \
  --upstream /path/to/kildealab/RadiSeq \
  --upstream-data /path/to/kildealab/radiSeqData \
  --out induce_bench_36M --scale 1000 --dsbs 5000 --repeats 3
python3 tests/integration/benchmark_induce_seq.py \
  --upstream /path/to/kildealab/RadiSeq \
  --upstream-data /path/to/kildealab/radiSeqData \
  --out induce_bench_144M --scale 4000 --dsbs 10000 --repeats 3
```
