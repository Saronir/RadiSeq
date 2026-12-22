# RadiSeq

RadiSeq simulates single-cell and bulk whole-genome sequencing (WGS) and INDUCE-seq.
It can read Standard DNA Damage (SDD) files from irradiation simulations, generate or replay
mutations with MutaGen, or sequence an undamaged reference.

[![DOI](https://zenodo.org/badge/666482390.svg)](https://zenodo.org/doi/10.5281/zenodo.13371311)

## Build and try the example

On Linux, build with a C++17 compiler, GNU Make, POSIX threads, zlib and OpenSSL
development headers. On Ubuntu or Debian, `sudo apt install build-essential zlib1g-dev libssl-dev`
installs the build dependencies.

Run these commands from the repository root.

```sh
make -j4
(cd example_test && ../RadiSeq ./TestParameters.txt)
```

The [small synthetic example](example_test/TestParameters.txt) uses the included reference,
two SDD files and a five-cycle test profile. It needs no genome download, CPU settings,
Python environment or external analysis tools. It checks the installation only.

Look in `example_test/output/` for two pairs of compressed FASTQ files,
`Run_summary_report.txt` and `simulation_manifest.json`. A completed run has
`"status": "complete"` in the manifest. To repeat the check without touching this
directory, run `make test-example` with Python 3 installed. For another simulation,
choose a fresh `output_directory_path`.

## Run your own simulation

Start with one of the templates below. Copy it, change the paths and settings in your
copy, then run `./RadiSeq my-run.txt`. Relative paths are resolved from the directory
where you launch RadiSeq. Use an uncompressed `.fa` file for WGS.

| Start from | Inputs |
| --- | --- |
| [Undamaged WGS](examples/modes/control-wgs.txt) | FASTA and ploidy |
| [SDD WGS](examples/modes/sdd-wgs.txt) | SDD and matching FASTA |
| [MutaGen generation](examples/modes/mutagen-wgs.txt) | FASTA, ploidy and mutation settings |
| [MutaGen replay](examples/modes/mutagen-replay.txt) | Original FASTA, same layout and one saved mutation JSON |
| [INDUCE-seq](examples/modes/induce-seq.txt) | SDD and matching reference for single-end reads |
| [INDUCE truth only](examples/modes/induce-truth-only.txt) | SDD for break and captured-fragment tables |

Copy a control template with `cp examples/modes/control-wgs.txt my-run.txt`.
The template assumes 22 autosomes followed by X and Y. Adjust the layout for your FASTA
before running it. The [parameter guide](docs/simulation-modes.md) explains the inputs,
coverage convention, custom sequencer profiles, SDD merging and optional resource controls.

The default build looks for `radiSeqData/` next to the executable. If you installed the
binary separately, set `RADISEQ_DATA_DIR` to the absolute path of that directory.
An explicit value takes precedence. Keep your settings in your own parameter file.

## Outputs and reproducibility

WGS writes paired gzip FASTQs by default. Set `compress_output = False` for plain FASTQ.
Single-cell filenames use the output index. The manifest maps each index to a sampled
cell and records the effective seed, input hashes, read counts and output sizes.

See [output safety and replay](docs/release-safety.md) for reference checks, cache reuse
and recovery from interrupted runs. The [changelog](CHANGELOG.md) summarizes changes that
can affect an existing simulation.

## Development

Run `make test` for local regression tests. See the [maintainer guide](docs/maintenance.md)
for the code map, CPU implementations and test commands. The [integration tests](tests/integration/README.md)
and [validation reports](tests/validation/README.md) cover larger synthetic workloads and
optional downstream analysis. These tools are separate from the normal build.

## Authors and acknowledgements

Felix Mathew and John Kildea · [Kildea Lab](https://kildealab.com/software/radiseq_simulator/)
· [Contact Felix Mathew](mailto:felix.mathew@mail.mcgill.ca) · [License](LICENSE)

RadiSeq uses read generation methods and some built-in Illumina quality profiles from
[ART](https://github.com/scchess/Art). We thank Weichun Huang and colleagues for making
their work available.

- Huang et al. [ART, a next-generation sequencing read simulator](https://doi.org/10.1093/bioinformatics/btr708).
  *Bioinformatics* 28, 593–594 (2012).
- Dobbs et al. [Precision digital mapping of endogenous and induced genomic DNA breaks by INDUCE-seq](https://doi.org/10.1038/s41467-022-31702-9).
  *Nature Communications* 13, 3989 (2022).
