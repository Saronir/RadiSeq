# RadiSeq scientific and performance validation suite

**Applies to the 3.0 release-safety candidate, after `RadiSeq-release-safety.patch`.** This is a test-only addition: it does not change the C++ simulation algorithms, parameter semantics or output format. It uses the current release manifest and retains the existing regression tests.

## Quick start

From the repository root on Linux:

```bash
make -j8
conda env update -n radiseq-validation -f tests/validation/environment.yml
conda activate radiseq-validation
make validation-suite VALIDATION_ARGS='--out integration-results/quick --threads 4 --sweep 1,2,8'
```

If the environment does not yet exist, use `conda env create -f tests/validation/environment.yml`. The simulation-only runner requires Python 3.11+, NumPy, Matplotlib, psutil, and `/usr/bin/time` (GNU time). You can use your existing validation environment with those packages instead. BWA/BWA-MEM2, samtools, bcftools and Delly are only required for the requested downstream stages. `make validation-diagnostics-test` checks the reporting code's FASTQ and SAM-coordinate logic without external tools. No network access is used by the runner. Output paths must be new and should not contain spaces (the legacy simulator parameter parser has limitations).

### Recommended release-gate command (8 CPU threads)

```bash
make validation-suite VALIDATION_ARGS='--out integration-results/release-10x --profile standard --bio full --threads 8 --regression --max-rss-gib 22 --min-available-gib 4 --min-free-gib 5'
```

`quick` uses two cells at 0.5× nominal per-cell WGS coverage with matched 0.05× data; `standard` uses 10× and matched 1×. Both use a random 24-record, ~2.99 Mbp reference and 46 diploid XY chromosome copies (~5.85 Mbp total per cell). These are intentionally scaled synthetic engineering tests, not human-genome or experimental sequencing validation. Add `--cells 4` for more cell-to-cell variability. The default three isolated DSBs per chromosome copy per cell are deliberately placed well away from chromosome boundaries; paired base damage and isolated single-strand breaks are also injected. These sites have no physical dose calibration. The header dose is a test fixture value only.

### Performance sweep (no external callers)

```bash
make validation-suite VALIDATION_ARGS='--out integration-results/perf-30M --bio simulation --profile quick --scale 10 --cells 4 --coverage 0.1 --threads 8 --sweep 1,2,4,16 --repeats 3 --max-rss-gib 22 --min-available-gib 4'
```

`--scale` multiplies all source chromosome lengths; supported range 1–10 (~3–30 Mbp source reference). Scale, coverage, number of cells, repeats and number of thread budgets all affect disk/time; every run retains its output. The full-genome GRCh38 test remains a separate benchmark (do not use this synthetic harness to claim GRCh38 performance). The runner is sequential, does not clear caches, and samples the process tree every ~50 ms. It records peak RSS via GNU time separately from the sampled summed process-tree RSS (shared pages can be counted more than once). Very short runs have measurement overhead, and sampled maxima may miss spikes. Output-tree logical bytes include final outputs, staging files and logs, deduplicated by inode; this is not allocated scratch disk space. Memory, disk and timeout guards attempt to terminate the process group; they are **not** hard OS/cgroup limits. Use a systemd memory-controlled scope if a strict cap is needed, and keep the workload synthetic. No automatic deletion or resume is attempted. Only newly created result directories are accepted.

## Stages and coverage

| `--bio` | Simulation checks | External alignment | Variant calling |
|---|---|---|---|
| `simulation` (default) | Yes | Not run | Not run |
| `align` | Yes | BWA-MEM2, or classic BWA if unavailable; samtools | Not run |
| `full` | Yes | BWA-MEM2 + samtools | Existing MutaGen bcftools/Delly workflow and truth evaluator |

All requested tools are checked before the suite starts; missing tools cause failure rather than a silent downgrade. The full stage requires MutaGen and optionally the negative control. The existing caller pipeline realigns the MutaGen high/low and negative-control datasets with its original parameters; these stage timings are not included in simulator wall times. Use `--profile standard` for full calling. At low depths stochastic caller recovery is expected to be poor; existing smoke thresholds (5% short-indel and 1% SV sensitivity on the original high-depth dataset, one-read tier) can be changed with `--min-indel-sensitivity` and `--min-sv-sensitivity`. Do not interpret these minimal smoke gates as publication-level validation. `--min-mapping-fraction` defaults to 0.90 for WGS on the random synthetic reference. No minimum capture threshold is imposed on empirical INDUCE because retention is stochastic. Controlled INDUCE exact aligned-end recovery is required when alignment is requested.

## Five datasets

- **Control WGS:** SDD-free, MutaGen disabled. Verify FASTQ integrity, absence of mutation truth, nominal read yield and distinct cell IDs. In full mode the caller results provide a negative control (false positive prediction clusters, sensitivity undefined).
- **SDD WGS:** 46 copies with known SDD mixed damage. Verify per-cell strand-fragment count, total strand-base conservation, zero ignored sites, completion manifest, no fragment failures, and no leaked segment budget. Compare read yield and alignment QC with the control. This checks aggregate fragmentation and base conservation, not exact SDD mask/cut coordinates; exact edit-map regression coverage comes from the existing C++ tests (`--regression`). SDD strand breaks and masked base lesions are not persistent variants; do not apply MutaGen-style VCF sensitivity to them.
- **MutaGen WGS:** SDD-free generation; configurable `--sv-frequency` (24) and `--indel-frequency` (20), Poisson means per mutated cell. Count biological truth events via the existing evaluator, retaining all mutation categories including reciprocal translocations and delins, rather than counting paired rows as two events. Produce matched low coverage by keeping or dropping complete read pairs with an independent reproducible random stream; identical mutation truth is copied to the lower-coverage dataset. The same cells are used at both depths, not independent cohorts. Report both realized pair counts and target coverage. All mutation classes appeared at the default smoke seed, but their counts are stochastic.
- **Controlled INDUCE-seq:** Same known DSB fixture as SDD WGS; 200 bp genomic fragments, unit retention, synthetic high quality, no insertion/deletion errors, isolated breaks. Independent expected DSB local and global coordinates, direction, exact fragment length, unique read IDs, all 2N captured ends, and exact oriented reference sequence are checked. In the external alignment stage, aligned 5′ ends must match these truth coordinates.
- **Empirical INDUCE-seq:** Same DSB fixture and bundled capture model/quality profile. Verify exact DSB truth, captured fragment coordinates, chromosome bounds, strand, unique read IDs, captured/read counts. Read lengths may be shorter than configured if the adapter sequence is exhausted. Report capture fraction, size distribution and chromosome dependence. No exact sequence test is imposed on the error-enabled reads. Captured ends are not equivalent to all induced DSBs.

For every simulation, the manifest must be complete, input reference digest must match, output byte lengths must match and temporary transaction state must be absent. All repeated runs use identical workload/seed and compare decompressed FASTQ, INDUCE CSV and mutation JSON digests. Manifests and the human-readable mutation report are excluded from byte parity (timing and non-deterministic text metadata). WGS FASTQ sequence/quality lengths, alphabet and Phred+33 ranges are checked, mates are streamed in lockstep, and WGS sequencing and segment memory accounting are checked. No huge per-read ID set is maintained for WGS; the suite does not claim a global duplicate-ID proof. `--regression` runs `make test`, `integration-modes`, `integration-replay`, `integration-induce` and `integration-safety`, covering previously implemented single/bulk modes, mutation replay, random edit-map cases, malformed inputs, output safety and other scientific regressions. The old external baseline comparison scripts remain available separately.

## Outputs

```text
integration-results/release-10x/
  REPORT.html              # Open locally in a browser
  REPORT.md                # Readable Markdown report with relative plot links
  report.json              # Full machine-readable result and scientific diagnostics
  performance.tsv          # Per simulator run (wall, CPU, RSS, throughput, output sizes)
  command_metrics.tsv      # Per monitored command, including external stages
  fastq_qc.tsv             # Per-file read/quality/base counts
  sdd_truth.tsv            # Known injected damage sites and copy IDs
  sdd_fragmentation.tsv    # Per-cell record/piece/base counts
  mutation_events.tsv      # Biological event counts/lengths/cell IDs
  matched_low.tsv          # Original vs retained mate pair counts
  induce_capture.tsv       # Eligible and captured ends per cell
  induce_fragments.tsv     # Captured read truth, strand, chromosome, endpoints
  alignment_summary.tsv    # When requested: mapping and break-end recovery counts
  chromosome_coverage.tsv  # When requested: samtools coverage summaries
  variant_metrics.tsv      # When requested: caller metrics by threshold/category
  caller_event_detection.tsv # When requested: truth-event detection matrix
  fixture.json
  reference.fa
  damage.sdd
  runs/<mode>/t<threads>_r<repeat>/
    parameters.txt
    radiseq.log
    radiseq.log.time
    radiseq.log.samples.tsv
    fastq/                 # Includes each simulation's completion manifest
  matched_low/
  alignment/               # Sorted BAM, BAI, coverage and logs when requested
  results/                 # Full caller workflow VCFs, IGV assets, truth metrics
  plots/
```

Unavailable data tables are empty, not filled with zeros. Inspect `report.json` status: `SIMULATION_ONLY_PASS`, `ALIGNMENT_PASS`, `FULL_PASS`, `FAIL`, or `RUNNING` (interrupted/incomplete). Errors return a nonzero exit status. Results and logs are retained after failures; renderer attempts to produce a partial report. Plots can be rebuilt without running simulations:

```bash
python tests/validation/plot_suite.py integration-results/release-10x
```

The plots include runtime, peak memory, CPU utilization, read throughput, sampled output-tree size and RSS trace, Phred scores by cycle, GC distribution, N base and read length fractions, raw nominal depth by cell, damage counts and strand-fragmentation, mutation truth counts and size spectra, matched pair counts, and INDUCE capture and fragment sizes. Alignment adds mapping rate, MAPQ, proper-pair TLEN, chromosome coverage, and signed INDUCE end error; full calling adds cohort-site sensitivity/precision across support thresholds, mutation-type sensitivity, and short-indel length sensitivity. Raw metric tables retain the denominators. Empty/undefined precision and sensitivity are not converted to zero. The short-indel sensitivity plot reports observed bins only; paired-event size uses the maximum component length (not a summed SV size).

### Interpretation

- Nominal WGS depth is emitted bases divided by diploid genome length. Aligned depth on a haploid reference is a different denominator, typically approximately twice nominal depth for autosomes in this XY model. Unmapped reads, clipping and indels affect achieved depth. `samtools coverage` uses its own default alignment filters; mapping-quality histograms use mapped primary reads only.
- INDUCE alignment scoring uses SAM `POS` for the forward strand and `POS + reference-consuming CIGAR length − 1` for the reverse strand, checks strand and contig, and reports exact/within `--end-tolerance` (default 2 bp) recovery. Secondary and supplementary records are not counted as independent reads. Soft-clipped bases are not extrapolated; unmapped and wrong-contig/strand reads remain in the primary-read denominator. The two homologs share a source sequence; alignments cannot establish homolog identity. Real GRCh38 repeats/adapter trimming require further mappability validation.
- Existing variant evaluator is **cohort-site**, not cell-genotype aware. Sensitivity is per truth event; precision is per prediction cluster. A prediction supported by a different cell can count as a site match. Review event matches, missed truth and unmatched clusters before interpreting caller metrics. No Manta run is implied. The pipeline uses the same Delly output across short-indel support tiers; SV sensitivity is therefore not an independent SV threshold sweep.
- Wall time and GNU time max RSS measure the full simulator invocation, including reference identity scan, staging and output synchronization. CPU seconds / wall second is an effective core-use indicator, not a percentage. Plot error bars show min–max over repeats, not confidence intervals. Do not compare absolute runtime between INDUCE and WGS as if their read workloads were equal.

## Comparing versions

Run the same configuration twice, supplying `--radiseq /absolute/path/to/other/RadiSeq --data-dir /absolute/path/to/other/radiSeqData` on the other run. Both builds need the release-safety manifest and mode interface. For pre-refactor KildeaLab comparisons, use the existing upstream benchmark instead. Then:

```bash
python tests/validation/compare_reports.py \
    integration-results/baseline/report.json \
    integration-results/candidate/report.json \
    --out integration-results/comparison.tsv
```

The comparator requires successful reports, identical reference checksums and workload settings. It compares matching mode/thread cases using median runtime and RSS, read counts, throughput speedup and output digest equivalence. It does not assert that different digests prove a regression, nor that the machines or compilers are identical. Compare on the same host, same build flags, same data profiles and with multiple repeats. Check raw manifests and `report.json` before claiming a speedup.

## CI and manual review

The added Linux `scientific-smoke` GitHub Actions job builds the simulator, runs diagnostic unit tests and simulation-only quick checks at one and two threads, and uploads the reports, plots, tabular metrics and logs. It does not upload FASTQs or the reference, install external callers, run GRCh38 or replace the existing sanitizer matrix. Full bioinformatics is an explicit local run. The primary files are `run_suite.py` (orchestration and guards), `diagnostics.py` (coordinate and FASTQ checks), `plot_suite.py` (reporting), `test_diagnostics.py` (unit cases), and `compare_reports.py` (matched-run comparisons).

Validation performed for this addition: actual release-safety binary, two cells, 0.5×/0.05×, five datasets, three thread budgets, two repeats; all 30 simulation invocations passed deterministic checks. Independent SAM-coordinate and malformed FASTQ unit cases passed. External BWA/BWA-MEM2, samtools, bcftools and Delly were unavailable in the development environment; alignment/calling orchestration and plot paths need local verification. GitHub Actions has not been executed on GitHub. No repository changes were pushed.
