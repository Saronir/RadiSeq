# RadiSeq performance experiments

See [the change log](CHANGELOG.md) for measurements. All commands run from the
repository root. Use Linux, GCC with native CPU support and LTO, GNU Make, Git,
Python 3.9+, util-linux, OpenSSL and zlib development headers. The scripts reuse
RadiSeq-Bench v1.1 in `~/Downloads/RadiSeq-Bench`. No Conda activation or
reinstallation is necessary on a machine with the working suite. Leave free
space for one trial at a time (allow 10 GB for standard).

## Reproduce phases 1 and 2

```bash
bash tools/performance/run.sh
```

This builds six pinned executables from Git objects, runs exact replay checks,
then benchmarks the standard workload on 16 logical CPUs with 96 MiB of segment
memory, one warmup and three timed repeats per build. The warmup is
measured but excluded from the summary. Change the settings with, for example,

```bash
CPUS=8 PROFILE=quick REPEATS=5 JOBS=6 bash tools/performance/run.sh integration-results/quick-01
```

Set `SUITE` to a different RadiSeq-Bench v1.1 path if needed. The build script
uses the original commits on this branch. Keep their history when importing.
For another run with the same binaries:

```bash
python3 tools/performance/stages.py --profile standard --cpus 16 --out integration-results/stages-02
```

| Name | Source | Change from preceding build |
|---|---|---|
| base | ec38ca0 | Same source as cfd7a2c, portable -O3 |
| native | ec38ca0 | -march=native -ffp-contract=off |
| lto | ec38ca0 | -flto=auto |
| encode | 3ca6e14 | Contiguous quality encoding |
| buffers | 137c57d | Reusable read templates and reverse buffers |
| ids | f21282c | Reusable identifier experiment, reverted after measurement |

One pass uses a shared seed across all six builds in shuffled order.
The runner times simulation through file close, then checks the completion
manifest, paired FASTQ structure, mate IDs, sample alignment and exact target
count using the suite. Each pass requires both file digests to agree across
all stages. FASTQs are discarded after checking. A failure stops the run.
Inspect `experiment.json`, `trials.csv`, `summary.csv` and per-run logs in the
fresh output directory. The reference and fragment weights come from the
same adapter as the cross-tool study. The 96 MiB limit controls segment
reservations, not total RSS. Avoid running competing jobs.

## Compare only the five retained simulators

```bash
python3 tools/performance/fast_five.py --out integration-results/fast-five-01
```

This rebuilds the current working tree with native LTO, replaces the dev entry
in a temporary config, and runs only RadiSeq dev, upstream RadiSeq, art_modern,
RandomReadsMG and NGSNGS. For the whole sweep add
`--cpus 1,2,4,8,12,16`. Use `--variant portable` for a portable optimized build
or `--variant native` to omit LTO. Use `--suite PATH` for a different suite.
The standalone suite and its installed tools are unchanged. Use this wrapper
for comparisons because the old suite's own run.sh still defaults to all eight.
The suite plots this candidate under the existing RadiSeq dev label.
Different simulator error models and package build flags limit comparisons.

## Build and profile the current checkout

```bash
make -f Makefile.native PERF=lto -j6
bash tools/performance/profile_cpu.sh
```

The binary is `objects-native/lto/RadiSeq`. The other PERF values are
`portable`, `native` and `profile`. Use `make -f Makefile.native PERF=lto -B`
after changing compiler or CPU. PERF presets set their own CXXFLAGS. The
regular build is unchanged. Native builds depend on the host instruction set.

The profile script requires binutils (gprof). It records a single-worker
6 Mb synthetic PE150 run at 12× with seed 424242. Treat sample shares as
approximate because instrumentation, inlining and symbol attribution affect
results. Compare throughput only with uninstrumented binaries. For additional
tests run `make -j6 test` and
`make integration-modes integration-replay integration-induce integration-safety`.
