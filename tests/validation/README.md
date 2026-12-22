# Synthetic validation reports

[Maintainer guide](../../docs/maintenance.md) · [Integration checks](../integration/README.md)

## Run a quick check

Build RadiSeq, install GNU time on `PATH` (Debian package `time`) and use Python
3.11+ with NumPy, Matplotlib and psutil. Run from the repository root.

```sh
make -j4
make validation-diagnostics-test
make validation-suite VALIDATION_ARGS='--out integration-results/quick --threads 4 --sweep 1,2'
```

Use a fresh result directory. The suite retains all runs, including failures.
The default `quick`
profile uses 0.5× and a matched 0.05× subsample. `--profile standard` uses 10×
and 1×. `--sweep` adds thread budgets to `--threads`. Use `--repeats` for timings
and `--regression` to run the [integration checks](../integration/README.md)
and unit tests alongside the suite.

## What the suite checks

| Dataset | Main checks |
| --- | --- |
| Control WGS | Read yield, distinct cell IDs and absence of mutation truth |
| SDD WGS | Fragment counts, conserved strand bases, no ignored damage and no leaked segment reservations |
| MutaGen WGS | Mutation events, matched low-depth pairs and shared truth |
| Controlled INDUCE | Known breaks, all expected ends, 200 bp genomic fragments and exact oriented sequences |
| Empirical INDUCE | Break truth, capture counts, strand, bounds and unique read IDs with the bundled error model |

All five use synthetic inputs. The suite checks the completion marker, reference
digest, file sizes and cleanup. It compares decoded FASTQs, mutation JSON and INDUCE
CSV digests across repeated settings. Exact SDD edit placement is checked separately
by `make test`. WGS depth uses the modeled diploid genome length. Alignment to a
haploid reference has a different denominator.

## Optional alignment and calling

`--bio simulation` is the default. `--bio align` adds BWA-MEM2 or BWA plus samtools.
`--bio full` requires BWA-MEM2, samtools, bcftools and Delly. The
[Conda environment](environment.yml) includes the Python dependencies and these tools.
Choose an output path without spaces for the full run because it exports IGV batch files.

```sh
conda env create -f tests/validation/environment.yml
conda activate radiseq-validation
make validation-suite VALIDATION_ARGS='--out integration-results/full --profile standard --bio full --threads 8'
```

For INDUCE, alignment checks use the aligned 5′ end, strand and chromosome. On the
reverse strand the endpoint is SAM POS plus reference-consuming CIGAR length minus
one. The identical homolog sequences cannot establish copy identity. For MutaGen,
sensitivity is per truth event and precision is per prediction cluster. The evaluator
matches sites across the cohort, so a match can come from a different cell. SDD lesions
and strand breaks are evaluated separately from inherited variant calls.

## Inspect and compare runs

Start with `REPORT.html`, `REPORT.md` or `report.json`. Success states are
`SIMULATION_ONLY_PASS`, `ALIGNMENT_PASS` and `FULL_PASS`. Inspect `runs/` and the
command logs if the status is `FAIL` or remains `RUNNING`. Rebuild plots with
`python3 tests/validation/plot_suite.py integration-results/quick`.

`performance.tsv` includes reference scanning, simulation, writing and synchronization.
`command_metrics.tsv` separates external stages. GNU time reports peak RSS. The process
tree is also sampled and can miss brief peaks or count shared pages twice. Disk metrics
use logical bytes. Resource guards are best-effort. Increase `--scale` (1–10), coverage,
cell count or repeats only with sufficient free space.

To compare two builds with the same manifest interface, run identical settings in
fresh directories, using `--radiseq` and `--data-dir` for the alternate build.

```sh
python3 tests/validation/compare_reports.py integration-results/baseline/report.json integration-results/candidate/report.json --out integration-results/comparison.tsv
```

Compare digests and read counts before interpreting median runtime and memory.
Keep compiler flags, host and data profiles fixed. The synthetic suite cannot
establish full-genome performance or caller accuracy on GRCh38.
