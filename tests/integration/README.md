# Integration checks

[Maintainer guide](../../docs/maintenance.md) · [Synthetic validation reports](../validation/README.md)

## Simulator checks

Run from the repository root with the [build dependencies](../../README.md#build-and-try-the-example)
and Python 3.11 or later. The tests generate their own inputs.

```sh
make -j4
make test
make integration-modes integration-replay integration-induce integration-safety
make integration-simulation INTEGRATION_ARGS='--coverage 1 --low-coverage 0.1 --threads 4'
```

| Target | Checks |
| --- | --- |
| `test` | Bundled example, sequencing modes, edit maps, statistical models, CPU paths and output buffers |
| `integration-modes` | Explicit and legacy parameter combinations, layout, invalid settings |
| `integration-replay` | Fixed-seed mutation generation and replay against saved truth |
| `integration-induce` | Break coordinates, capture, strand, read sequence, cache use and thread budgets |
| `integration-safety` | Reference mismatch, output collisions, failed writes, signals and cleanup |
| `integration-simulation` | Fresh synthetic genome, FASTQs, matched subsample, mutation truth and negative control |

For an optional comparison with a separately built upstream checkout, run
`make integration-induce INDUCE_ARGS="--upstream /path/to/upstream/RadiSeq --upstream-data /path/to/upstream/radiSeqData"`.
The test compares shared behavior and uses independently expected chromosome sequences
where the implementations differ.

## External analysis

To exercise alignment and variant calling, install the separate [Conda environment](environment.yml).
Run the full test at its default coverage.

```sh
conda env create -f tests/integration/environment.yml
conda activate radiseq-integration
make integration-test
```

The simulation and full targets use fresh result directories under `integration-results/`.
To name a run, pass `INTEGRATION_ARGS='--threads 8 --out integration-results/first-run'`
with a path that does not yet exist. IGV batch export in the full test requires
an output path without spaces. See `python3 tests/integration/run.py --help`
for binary, data and threshold options.

Open `report.json` first. `SIMULATION_ONLY_PASS` covers simulator checks.
`INTEGRATION_PASS` also covers BWA-MEM2, samtools, bcftools and Delly. Check
`radiseq.log` under each simulated dataset or `results/<dataset>/pipeline.log`
for the first error. The full run retains BAMs, calls, IGV assets and truth metrics.

## Interpreting the results

The default high-depth dataset contains two mutated cells at 10× nominal depth per
cell. The 1× dataset keeps complete pairs sampled from the high-depth reads, so both
depths share the same truth. The separate negative control contains no true mutations.
Event frequencies are synthetic and serve to exercise all supported classes.

The simulator checks mate synchronization, IDs, lengths, alphabet, quality encoding,
gzip integrity, cell mapping and yield within 20% of nominal coverage. The external
test also checks BAM integrity and a 90% primary mapping threshold. The high-depth
`one_read` tier has low smoke-test thresholds of 5% short-indel and 1% structural
variant sensitivity. These checks detect gross pipeline failures. They cannot
establish scientific sensitivity. Low-depth metrics are descriptive, and sensitivity
is undefined for a control without truth events.
