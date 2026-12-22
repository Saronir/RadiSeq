# Performance experiments

These scripts reproduce experiments from the development branch. Use the
[validation suite](../../tests/validation/README.md) for routine regression checks.
A normal build, simulation or test run does not depend on this directory.

## Compare FASTQ writers

The [compression comparison](phase15.py) runs plain, serial gzip and parallel gzip
with matched seeds, then checks both decoded mates through end of file. It requires
Linux, GCC, at least six available logical CPUs, AVX2, POPCNT, AVX-512F/BW and a
separate RadiSeq-Bench v1.1 checkout.

```sh
bash tools/performance/phase15.sh --help
SUITE=/path/to/RadiSeq-Bench bash tools/performance/phase15.sh --profile quick --cpus 8 --rounds 3 --warmup
```

This builds the LTO executable and writes a new `integration-results/phase15-*`
directory. Compare medians, CPU time, file sizes and peak memory on the same host.
The benchmark forces a CPU configuration that may differ from the simulator defaults.

## Earlier comparisons

- `python3 tools/performance/fast_five.py --help` lists the cross-simulator options.
  It uses an existing RadiSeq-Bench installation and its installed simulators.
- Earlier numbered scripts can depend on specific commits, profiles, hardware or
  tool versions. Run them from a development checkout containing those commits.
- [Original invocation notes](https://github.com/Saronir/RadiSeq/blob/8f82b47cba965de7bada67558eae897929b2e039/tools/performance/README.md)
  and [experiment log](https://github.com/Saronir/RadiSeq/blob/8f82b47cba965de7bada67558eae897929b2e039/tools/performance/CHANGELOG.md)
  preserve the historical settings and results. To read them offline use
  `git show 8f82b47:tools/performance/README.md` and `git show 8f82b47:tools/performance/CHANGELOG.md`.
