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

### Compare RadiSeq and NGSNGS on the same storage

```bash
RADISEQ_BASE_CALL=avx512 python3 tools/performance/fast_five.py --head-to-head --repeats 6 --out integration-results/paired-$(date +%Y%m%d-%H%M%S)
```

This uses the production checkout and the existing NGSNGS installation.
The experimental writeback code is absent. The command above keeps the
7700X phase 6 error path, 16 logical CPUs, 96 MiB RadiSeq segment budget,
120 Mb at 20× and plain PE150. One warmup per tool precedes six timed
rounds. Order seed 84 in RadiSeq-Bench v1.1 gives each tool three starts
in first position for this schedule. Verify the order in experiment.json.

Use the same output filesystem for both tools. Compare per-round wall
times and fastq_bytes in trials.csv alongside the audits in quality.csv.
The timer ends at process exit. RadiSeq synchronizes its outputs during
commit. The harness does not impose a common synchronization policy or
equal FASTQ byte counts. This measures end-to-end behavior for the selected
configurations. It cannot establish equivalent error models or durability.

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

## Phase 3 · Quality sampling

From the repository root run the following command for the standard 16-CPU,
96 MiB comparison. It requires the phase 2 parent commit fd67f5e, Linux x86
with AVX2, GCC, and the same RadiSeq-Bench v1.1 installation. Keep the Git
history so git archive can build the original reference executable.

```bash
bash tools/performance/phase3.sh
```

For the smaller experiment recorded in the change log use

```bash
CPUS=8 PROFILE=quick REPEATS=5 bash tools/performance/phase3.sh integration-results/phase3-quick
```

The script builds both versions with PERF=lto. It checks CDF endpoints and
alias probabilities, tests four replay fixtures across three thread budgets,
then shuffles the three methods within each pass. It writes the results under
integration-results/quality-<timestamp> unless given a fresh path. The default
is one warmup and five timed trials for each of three methods. Allow about
100 GB of cumulative FASTQ writes for the standard comparison. Only the
current trial needs to fit on disk. The earlier six-build phase 1 and 2
script is independent. No other simulator runs in the phase 3 experiment.

- `summary.csv` reports throughput medians and ranges. Use vs_base_pct for
  comparisons with the original phase 2 binary. step_pct compares adjacent rows.
- `trials.csv` records both mate hashes, quality statistics, wall time,
  CPU seconds and peak RSS. See the individual trial folders for cycle data.
- `micro.csv` isolates the current binary's three sampler paths with the
  same RNG, result vector and rolling checksum. One worker draws 30 million
  scores per invocation, separately for the HiSeq2500 v150 R1 and R2 profiles.

### Selecting the sampler

Unset RADISEQ_QUALITY_SAMPLER or set it to auto for the normal build.
Simulation manifests include the resolved quality_sampler when generating
reads. The setting applies to WGS and INDUCE-seq. For one invocation use

```bash
RADISEQ_QUALITY_SAMPLER=alias ./objects-native/lto/RadiSeq Parameters.txt
```

| Setting | Behavior |
|---|---|
| auto | Use indexed quality from phase 6 onward. |
| indexed | Select an interval by high bits, preserving the binary sampler’s seeded outputs. |
| binary | Original integer lower_bound search. |
| avx2 | Compare thresholds in groups of eight. Fail if unavailable. |
| simd256 | Gather indexed scores for eight cycles using AVX2. |
| simd512 | Gather indexed scores for sixteen cycles using AVX-512F and BW. |
| alias | Integer Walker alias. Match the same probability law with different seeded reads. |

A portable build uses function-specific AVX2 targeting on GCC/Clang x86.
Use the portable build for CPUs other than the compilation host. Native LTO
may use host-specific instructions elsewhere. Replaying an alias simulation
requires the same sampler, effective seed, parameters and compatible build.
The sampler choice is an environment variable, separate from the parameter file.

To benchmark the selected method against the retained external tools,
run fast_five.py with the same environment setting. The default is auto.

## Phase 4 · SIMD reverse complement

Run from the repository root on the 7700X with the existing RadiSeq-Bench
v1.1 installation. This experiment launches only RadiSeq.

```bash
bash tools/performance/phase4.sh
```

This rebuilds the phase 3 executable at 2b4e72c and the current engine
with identical native LTO flags. Keep the phase 3 Git history. The driver
requires AVX2, AVX-512F, AVX-512BW and POPCNT for the three-way comparison.
It fixes quality sampling at AVX2, compares both FASTQ digests for every
seed and verifies selected methods in the manifests. The phase 3 control
predates the reverse_complement manifest field.

Defaults are the 120 Mb synthetic reference, 20×, PE150, plain FASTQ, 16
logical CPUs, 96 MiB segment budget, one warmup and five timed passes per
method. Allow about 100 GB of cumulative writes. Each trial is deleted after
validation. The driver retains logs, hashes, metrics and per-cycle statistics
under integration-results/reverse-<timestamp>. For the smaller VM experiment:

```bash
PROFILE=quick CPUS=8 REPEATS=7 bash tools/performance/phase4.sh integration-results/rc-quick
```

Set SUITE to override the RadiSeq-Bench directory or JOBS for compilation
parallelism. Compare vs_base_pct in summary.csv to the phase 3 control.
The step_pct column compares adjacent rows. The isolated micro.csv reports
the public reverse-complement function on one CPU for 500,000 150-base
reads and 32 long reference sequences per pass. Report these separately
from full simulation throughput.

### Selecting the reverse-complement implementation

The environment variable RADISEQ_REVERSE_COMPLEMENT is read once per
process. Its values are auto (default), scalar, avx2 and avx512. Auto tries
AVX2, then AVX-512F/BW, then scalar. Unavailable explicit choices fail.
Native builds still require a compatible CPU elsewhere in the program.
To force one implementation for the five-tool benchmark, run for example

```bash
RADISEQ_REVERSE_COMPLEMENT=avx512 python3 tools/performance/fast_five.py --out integration-results/fast-five-rc512
```

The earlier phase3.sh experiment pins reverse complementation to scalar so
its quality comparison remains isolated. Run make test-reverse-complement
to test supported paths separately. Inputs shorter than one full vector use
the scalar fallback. The hot read path omits counting. The reference path
returns the original known-base count and GC fraction.

## Phase 5 · Bulk RNG and SIMD base-call errors

Run from the checkout on the 7700X. This comparison runs RadiSeq only,
using the existing RadiSeq-Bench v1.1 installation and phase 4 commit
26eae29. Keep that commit available to git archive.

```bash
bash tools/performance/phase5.sh
```

The script builds both engines using the same native LTO flags. It checks
MT19937 word order and error decisions, runs 72 replay cases and measures
four configurations on the same deterministic PE150 workload. Quality
sampling and reverse complementation are both fixed to AVX2. Each pass
has one seed shared by all four methods in randomized order. Each run must
match its peers' R1 and R2 hashes and pass the usual FASTQ audits. The
default is one warmup and five timed runs per configuration, 16 logical
CPUs, 96 MiB segment budget, 120 Mb at 20× and uncompressed FASTQ.
Allow about 135 GB of cumulative writes, with one trial retained at a time.

For the smaller experiment reported in the change log, use

```bash
CPUS=8 PROFILE=quick REPEATS=7 bash tools/performance/phase5.sh integration-results/base-call-quick
```

The default results directory is integration-results/base-call-<timestamp>.
Use vs_base_pct in summary.csv for changes relative to phase 4. Compare
the vector medians directly with bulk to isolate error screening. The
step_pct column compares adjacent rows. The micro.csv file reports raw
generator words and simulated base calls in millions per second on one CPU.
These are separate from whole-program throughput. Set SUITE and JOBS to
override the suite location or number of build jobs.

### Choosing a path

Set RADISEQ_BASE_CALL before launching RadiSeq. The manifest records
base_call_method. This option applies to WGS jobs and INDUCE-seq cells.

| Value | Generator for read jobs | Error decisions |
|---|---|---|
| scalar | std::mt19937 | Original scalar loop |
| bulk | Block MT19937 | Scalar |
| avx2 | Block MT19937 | Screen 8 bases at a time |
| avx512 | Block MT19937 | Screen 16 bases at a time |
| auto (default) | Block MT19937 | AVX2 where supported, otherwise scalar |

The old phase 4 executable is the benchmark control. The scalar option in
the new executable is also included in replay tests. The SIMD paths need
buffered words for non-consuming lookahead. Neither changes the RNG family,
base quality law, N handling or substitution rejection rule. All three
new paths use the same sequence of 32-bit words. Mutation generation and
allocation continue to use standard engines.

The three optimized paths can be selected independently of the quality and
reverse-complement options. For example, to compare the AVX-512 error
path against the retained simulators, run

```bash
RADISEQ_BASE_CALL=avx512 python3 tools/performance/fast_five.py --out integration-results/fast-five-errors512
```

A runtime probe checks the standard library's two-word, low-first mapping
for uniform doubles. If the mapping or CPU is unsupported, auto uses bulk
with the standard scalar distribution. Explicit unavailable paths fail.
The full four-way experiment requires all paths. Use make test-base-call
for the subset available on a different host. Use portable builds when
moving executables to CPUs with different instruction sets.

## Phase 6 · Profile and compare five pinned builds

On Linux x86-64 with GCC, binutils, AVX2 and RadiSeq-Bench v1.1, run

```bash
bash tools/performance/phase6.sh
```

This runs RadiSeq only. It rebuilds five commits, tests the optimized
sampler against the standard engine and checks exact FASTQ replay in 60
simulations. Each matched round uses a shared seed and shuffled build order.
The comparison fixes AVX2 reverse complementation and AVX2 errors. Set
P6_BASE_CALL=avx512 or P6_BASE_CALL=bulk to change the error path for all
five builds together. To compare on the 7700X with its fastest observed
phase 5 error setting, run

```bash
P6_BASE_CALL=avx512 bash tools/performance/phase6.sh
```

The default workload is 120 Mb at 20×, 16 logical CPUs, 96 MiB segment
budget, one warmup and five timed trials per build. With two extra profile
runs this writes about 180 GB cumulatively. Keep about 10 GB free for one
trial and build files. The temporary executables are removed on exit.
Results are under integration-results/phase6-TIMESTAMP. An optional first
argument sets a fresh results directory. To reproduce the smaller VM run

```bash
PROFILE=quick CPUS=8 REPEATS=7 bash tools/performance/phase6.sh
```

| Stage | Commit | Change over preceding stage |
|---|---|---|
| phase5 | 918565d | Actual previous release on this branch |
| load | ed475b2 | Classify reference bytes by table and uppercase during extraction |
| direct | a89abeb | Select the worker engine once per read and store qualities by index |
| buckets | db65454 | Index each cycle’s cumulative probabilities by the high bits of the draw |
| tickets | e178839 | Specialize the fixed uniform range while preserving rejection draws |

The last two stages replace the AVX2 quality comparison with an indexed
lookup. They retain direct bulk-engine access. The original binary, alias
and AVX2 choices remain available. The index uses 612 bytes per cycle
plus the CDF, about 179 KiB of index entries for both 150-cycle mates.
The fixed-range implementation checks the standard-library mapping and
uses the library distribution on unsupported builds. To test that fallback
at compile time define RADISEQ_STD_QUALITY_DRAWS.

### Reading the measurements

For PE150, throughput in Mbp/s is audited read pairs × 300 ÷ 1,000,000 ÷
elapsed seconds. Both mates contribute even where they overlap. The clock
starts immediately before launching the CPU-pinned command and stops at
process exit. It includes reference ingestion, simulation, FASTQ writing
and close. Synthetic input creation, auditing, profiling and hash checks
are outside the timed runs. RadiSeq calls fsync on staged output files and
directories during transaction commit. The harness adds no system-wide
flush. Throughput alone cannot establish fidelity or equivalent model cost.

- summary.csv gives medians, ranges, percentage change from the previous
  row and change from phase 5. trials.csv includes warmup as repeat zero,
  both FASTQ digests, CPU seconds, peak RSS and audit fields.
- micro.csv measures 30 million quality draws per trial including a checksum.
  Each method must match every other checksum and the next raw RNG word
  for its mate. The load stage has identical quality code to phase 5.
- profile.csv comes from two additional runs with matched warmup hashes.
  A Linux SIGPROF sampler records instruction pointers in each simulator.
  Symbols are approximate under LTO and sampling can favor some threads.
  Divide by in_executable for a share of RadiSeq code samples, or by total
  to include libraries. These percentages do not measure wall time or
  waiting. Set SAMPLE=0 to omit these runs on hosts that restrict profiling.
- experiment.json, revisions.txt and compiler.txt identify the build inputs.
  Historical experiments with a previous control and the working checkout
  as candidate can change as the checkout advances. The phase 6 comparison
  pins all five builds.

### Replay wall timings from an existing phase 6 run

```bash
python3 tools/performance/phase6_timing.py
```

This selects the most recently written integration-results/phase6-*/trials.csv.
For a specific run, pass the directory containing that CSV as the first
argument. Keep the original synthetic reference, fragments, experiment.json,
the phase 6 Git history and the same RadiSeq-Bench v1.1 installation.
Use SUITE to override its directory. Run on the original machine with the
same CPU affinity available. The script supports the standard ordered bulk
pipeline with a CPU limit of at least five.

The script instruments a temporary archive of e178839, recompiles it and
replays the tickets warmup and up to three timed seeds by default. Use
--repeats to change the number. It uses the experiment's base-call choice.
Both FASTQ hashes must match the recorded trial for each seed. No other
simulator is run. The script removes each FASTQ pair after checking it.
Expect about 22 GB of cumulative FASTQ writes at the standard setting.
Logs and timing.csv go into a new timing subdirectory in the results folder.

The timing.csv duration fields are in seconds. Terminal durations are in milliseconds.
Layout, identity and template construction run before bulk sequencing.
Bulk includes engine setup, the concurrent pipeline and file close.
The pipeline includes all worker, writer and dispatcher activity. Do not
sum overlapping measurements. Worker values are means over generation
workers. Writer write measures calls to output both mates, including
buffering and any stalls. Writer close includes creating the staged names and
removing partial names. The final file and directory syncs occur during
transaction commit after the bulk phase. Queue calls include waiting and scheduling.

- A large worker_generate fraction alongside substantial writer_pop means
  the writer often waits for completed blocks. Investigate read generation.
- A large writer_write fraction alongside substantial worker_pop can reflect
  output backpressure. Check credit_wait and queue behavior together.
  Credit waits alone are expected with a bounded pipeline.
- Long serial startup can dominate improvements to parallel loops. Inspect
  the separate layout, identity and template_index spans before combining
  any passes. Retain all validation and reference identity checks.

Use uninstrumented phase6.sh trials for throughput comparisons. These
diagnostics measure elapsed intervals and add some instrumentation cost.

### Test earlier FASTQ writeback on Linux

```bash
python3 tools/performance/phase6_timing.py --compare-writeback --repeats 5
```

The script uses the original tickets seeds, CPU affinity and base-call
method. It alternates which method runs first within each pair. One warmup
per method is excluded. Five timed pairs plus warmups write about 67 GB
of FASTQs in total with the standard workload. Only one pair of files
is needed at a time. Use the same filesystem for both methods. The plain
mode alone remains available by omitting --compare-writeback.

The instrumented comparison uses the benchmark's wait4 timer. It checks
the two recorded FASTQ hashes, total bytes and expected writeback request
counts for every run. It requires the Linux sync_file_range interface.
An unsupported request fails the diagnostic and records the error in the
trial log. A smoke workload below 32 MiB per mate cannot test this change.

- Plain follows the normal stream path. Writeback keeps the temporary
  file descriptor open and requests writeback of each full 32 MiB range
  of that mate with SYNC_FILE_RANGE_WRITE during generation. The request
  may itself take time. It does not guarantee durability.
- r1_hint and r2_hint are included in writer_write. The two stream closes
  (including closing the extra descriptor for writeback), link calls and
  partial-name removals are all included in writer_close.
- commit includes fastq_sync, the calls to synchronize both staged FASTQs.
  Both modes keep the same final synchronization, no-overwrite checks
  and completion manifest. File close and transaction commit are separate.
- Select using end-to-end wall time across matched seeds. Check the pipeline
  and commit spans to see whether a shorter close simply moved work.
  Medians of separate operations need not add to a median total.

The alternate implementation exists only inside the temporary diagnostic
build. It does not modify the simulator binary, repository engine code,
operating system settings or earlier benchmark outputs.

## Phase 7 · Reference processing

Run the phase 6 baseline and three cumulative candidates on the same machine.

```bash
bash tools/performance/phase7.sh
```

The runner builds clean snapshots under a temporary directory and removes
them on exit. It leaves existing executables alone. The default settings
match the Ryzen 7 7700X comparison with 16 logical CPUs, 96 MiB of segment
memory, 4,096 fragments per job, indexed quality, AVX2 reverse complement
and AVX-512 base calls. It needs the phase 6 commit and the phase 7 history.
The only simulator in this sweep is RadiSeq.

- `phase6` is the production tickets build at `e178839`.
- `scan` reuses the standalone layout scan and raw digest at `4867166`.
- `fast` adds block validation at `c5c78c0`.
- `template` adds direct mapped strands and reuses diploid copies at `cb12cc6`.

Reference cases and replay run first. The default standard profile generates
120 Mb across 16 contigs at 20×, or eight million 150 bp read pairs per run.
Four warmups and 20 measured runs write about 134 GB of plain FASTQ in total.
Only one trial's FASTQs are kept at a time. Use the same filesystem as the
earlier head-to-head. A quick check on an AVX2 machine can use

```bash
P7_BASE_CALL=avx2 CPUS=8 PROFILE=quick REPEATS=3 bash tools/performance/phase7.sh
```

The default output directory is `integration-results/phase7-<timestamp>`.
An optional first argument supplies a fresh directory. The results include

- `trials.csv` and `summary.csv` for shuffled end-to-end trials, with the
  same seed for all builds in a round. The runner checks pair counts,
  FASTQ hashes, raw reference SHA-256, full ordered identity and selected
  algorithms. Hashing by the harness happens outside the timed interval.
- `reference.csv` for a **separate** randomized replay of the same reference
  at 0.05×. Time runs from launching the process through receipt of the
  flushed validation message, including launch, configuration and storage
  checks. Each process then finishes and both mates are checked. This timer
  includes startup overhead and cannot be added to the full trial time.
- `revisions.txt`, `compiler.txt` and `experiment.json` for reproducibility.
  Executable paths point into temporary build directories.

The final table excludes pass zero and compares every candidate against
phase 6. Saved milliseconds are differences of medians. Wins use paired
wall times. Rerun the summary with `python3 tools/performance/phase7_summary.py DIRECTORY`.
On standard, 2,400 million emitted bases must finish within 3.000 seconds
for 800 Mbp/s and 2.400 seconds for 1,000 Mbp/s. Check the end-to-end
medians on the target host before drawing conclusions about either goal.

## Phase 8 · SIMD quality sampling

Run from the repository root on the Ryzen 7 7700X with the existing
RadiSeq-Bench v1.1 directory. One invocation builds, validates and times
all three configurations.

```bash
bash tools/performance/phase8.sh
```

The runner uses the phase 7 indexed sampler at `ae53f0d` as its baseline.
Both SIMD options run the same candidate binary at `f49b6f0`. The log
therefore shows the same executable path for both. The runner checks the
selected algorithm in every manifest. Base calls stay on AVX-512 and
reverse complementation stays on AVX2. All builds use native GCC LTO.

The new samplers parallelize consecutive cycles of the same read. The
phase 3 `avx2` setting instead compares thresholds within one cycle. The
new paths require compatible libstdc++ ticket mapping and CPU support.
Explicit unavailable selections fail. With a standard worker engine,
the indexed scalar path preserves that engine's original distribution.
The standard sweep uses bulk workers. For those workers, a group with
a rejected ticket or an MT block boundary is sampled in scalar order.
A dense bucket uses a full lookup with the same ticket. The final six
cycles of a 150-base read are scalar for either width.

### Measurements

The default 16-CPU run uses 96 MiB segment memory, 4,096 fragments per job,
automatic in-flight limits and plain PE150 reads. Each trial emits eight
million pairs. The three warmups and 18 timed runs together write about
118 GB of FASTQ. Each trial is removed after validation. Allow at least
10 GB of free space on the same filesystem as previous runs.

- Six timed rounds use each possible configuration order once. Each round
  uses one seed for all three methods. Changing `REPEATS` to a multiple
  of six retains this balance.
- `trials.csv` records end-to-end times, CPU use, memory, FASTQ digests
  and sample statistics. `summary.csv` reports the median and range.
  Use `vs_base_pct` to compare either candidate with phase 7.
- `micro.csv` measures each mate independently on one logical CPU.
  Each invocation generates 30 million scores, including the rolling
  checksum in the timed loop. This check also compares the next MT word.
- The last table shows the median of paired wall-time savings and the
  number of rounds each candidate won. Larger positive savings are better.
  Reprint it with `python3 tools/performance/phase8_summary.py DIRECTORY`.

The pinned test builds are temporary. The normal default remains indexed.
For a smaller run use `PROFILE=quick CPUS=8 bash tools/performance/phase8.sh`.
The full comparison requires AVX2, POPCNT and AVX-512F/BW. It runs only
RadiSeq. Keep the standard workload for comparisons with the 805.27 Mbp/s
Ryzen result.

## Phase 9 · Paired FASTQ output

Run from the repository root on the Ryzen 7 7700X using the existing
RadiSeq-Bench v1.1 installation. The experiment uses RadiSeq only.

```bash
bash tools/performance/phase9.sh
```

### Configurations

| Stage | Packing | Mate writes | File closing |
|---|---|---|---|
| phase8 | Per-job strings | Serial | Serial |
| buffer | Reusable slots | Serial | Serial |
| finish | Reusable slots | Serial | Overlapped |
| split | Reusable slots | Overlapped | Overlapped |

The baseline uses phase 8 at `0545fb1` with the default indexed quality
sampler. The other three rows use one executable at `2941e06` with
different `RADISEQ_FASTQ_MODE` values. Seeing the same path for all three
is expected. Check `fastq_mode` in each new simulation manifest. The script
verifies it along with indexed quality, AVX2 reverse complement, AVX-512
base calls, reference identity, counts and exact FASTQ hashes. Quality
sampling remains fixed throughout this comparison.

Phase 10 defaults to `finish` for plain paired
output with an explicit total thread budget of at least five. Other settings
default to serial `buffer` scheduling. The pinned trial modes are explicit
and independent of this choice. To force the split writer on an ordinary
native LTO build, run

```bash
make -f Makefile.native PERF=lto -j6 all
RADISEQ_FASTQ_MODE=split ./objects-native/lto/RadiSeq Parameters.txt
```

Single-end output or a total budget of one uses serial output. At two to
four threads the fused coordinator already handles dispatch, so a split
request uses `finish`. At five or more, or with the legacy worker setting,
the existing coordinator can consume R2 in the same block order as R1.
The pool size stays fixed. Both streams close successfully before the
first file is published. Normal completion still requires final output
synchronization and the manifest. INDUCE uses its own output path.

The number of reusable slots follows the existing in-flight limit. Each
slot retains its largest allocated capacity until the cell finishes.
The segment budget covers sequence contexts separately. The split path
sends only slot IDs to the coordinator and returns each slot after the
second mate write. Both gzip and plain FASTQ follow the same rules.

### Benchmark design

The default run uses 16 logical CPUs, 96 MiB segment memory, 4,096 fragments
per job, automatic in-flight limits, a 120 Mb reference at 20× and eight
million PE150 pairs per trial. Four warmups and 16 timed runs write about
112 GB of plain FASTQ in total. One trial is retained at a time during
validation. Allow at least 10 GB free on the filesystem used for phase 8.

Within each group of four timed rounds, every configuration runs once
in each position and immediately follows every other configuration once.
Each round uses a shared seed. For a longer standard comparison, use
`REPEATS=8 bash tools/performance/phase9.sh`. For the local test profile use
`CPUS=8 PROFILE=quick REPEATS=8 bash tools/performance/phase9.sh`.

Read `summary.csv` for throughput medians, ranges and percentage differences.
The final table also shows same-seed wall differences, wins, CPU seconds,
peak RSS and emitted FASTQ GB/s. The latter uses both mate file sizes and
the full process wall time. It includes headers, qualities and delimiters.
Mbp/s counts sequence bases only. Repeat the table with
`python3 tools/performance/phase9_summary.py DIRECTORY`. The runner keeps
individual logs, manifests, hashes and trial measurements, then removes
its temporary builds.

## Phase 10 · GCC profile-guided optimization

From the repository root on the Ryzen 7 7700X, run

```bash
bash tools/performance/phase10.sh
```

The Linux runner uses GCC, GNU Make, Git, Python and the existing
RadiSeq-Bench v1.1 directory. This four-way sweep requires AVX2, POPCNT
and AVX-512F/BW. The compiler must support native LTO and the PGO flags
in `tools/performance/pgo.mk`. The experiment was tested with GCC 14.2.
It does not change the installed simulator or compiler.

| Stage | Compiler optimization | Quality sampler |
|---|---|---|
| phase9 | Native LTO | Indexed |
| pgo | Native LTO with profile feedback | Indexed |
| lto512 | Native LTO | SIMD512 |
| pgo512 | Native LTO with profile feedback | SIMD512 |

Both final binaries come from the same source revision, `181f10f`. The
control reproduces the phase 9 finish configuration. The only source
change to the engine since the phase 9 benchmark is the default selection
of finish for plain paired runs at explicit budgets of at least five.
All four configurations explicitly use finish, AVX2 reverse complement
and AVX-512 base calls. Only the two sampler choices and the presence of
compiler profile feedback vary. Normal builds still use indexed quality.

### Training and verification

1. Compile an isolated, instrumented native LTO build using atomic
   counters for the threaded workload. Run both samplers on a 6 Mb
   synthetic reference at 2× with seed 910731. Each training run emits
   40,000 read pairs. Check both mate hashes and the reference identity.
2. Check for a nonempty profile for every translation unit. Force a full
   rebuild in the same object directory with profile feedback. GCC treats
   missing or incompatible profiles as errors. Partial training lets GCC
   optimize functions outside the training workload without treating them
   all as cold. Both quality samplers contribute to one shared profile.
3. Force a clean recompilation with the usual native LTO flags for the
   control. Verify exact replay and failure handling with both binaries
   and both samplers. The profile files must remain unchanged.
4. Use a different synthetic reference and seed series starting at 424242
   for timing. Check the executable digest, algorithm selections, reference
   identity and identical FASTQ hashes. The instrumented build, training,
   replay and warmup times are excluded from the reported medians.

### Reading and reusing the results

The default standard workload uses 16 logical CPUs, 96 MiB segment memory,
4,096 fragments per job, a 120 Mb reference at 20× and eight million PE150
pairs per run. Each group of four timed rounds balances all positions and
adjacent configuration pairs. Four warmups and sixteen measured trials
write about 112 GB of FASTQ in total. Allow 10 GB free on the same filesystem
used for the phase 9 comparison. The runner deletes each trial's FASTQs
after checking them.

Compare `pgo` against `phase9` to isolate PGO with indexed sampling.
Compare `pgo512` against `lto512` for PGO with SIMD sampling, and against
`pgo` for the sampler effect after training. Positive paired savings mean
that the candidate took fewer milliseconds in the median matched round.
The throughput percentages compare the medians of each configuration.
At 2,400 Mbp per trial the target of 1,000 Mbp/s requires 2.400 seconds.

The runner prints the results directory at completion. It contains
`trials.csv`, `summary.csv`, `experiment.json`, logs and manifests,
`training.json`, GCC profile checksums, compiler logs and both final
machine-specific executables. The temporary training build is removed.
To choose the output directory explicitly, pass a fresh path as the only
argument. For example, a smaller eight-round comparison uses

```bash
CPUS=8 PROFILE=quick REPEATS=8 bash tools/performance/phase10.sh integration-results/phase10-quick
```

To repeat the summary, run `python3 tools/performance/phase10_summary.py DIRECTORY`.
To use the trained binary on the same machine, set `run` to the directory
printed by the sweep and supply a parameter file with a fresh output path.

```bash
RADISEQ_DATA_DIR="$PWD/radiSeqData" RADISEQ_QUALITY_SAMPLER=indexed \
RADISEQ_BASE_CALL=avx512 RADISEQ_REVERSE_COMPLEMENT=avx2 RADISEQ_FASTQ_MODE=finish \
"$run/bin/RadiSeq-pgo" Parameters.txt
```

Change the sampler to `simd512` to reproduce the other profiled setting.
The compiled executables are native to the build machine and tied to
the pinned source. Rebuild after changing the source or CPU target.

## Fixed-reference comparison after phase 10

Run these separately on the same filesystem from the same checkout. The
following subshell keeps the 7700X phase 9 control settings local to the run.

```bash
(
  set -e
  export RADISEQ_QUALITY_SAMPLER=indexed RADISEQ_FASTQ_MODE=finish
  export RADISEQ_REVERSE_COMPLEMENT=avx2 RADISEQ_BASE_CALL=avx512
  for profile in standard sustained; do
    python3 tools/performance/fast_five.py --profile "$profile" --cpus 16 --repeats 5 \
      --out "integration-results/five-$profile-$(date +%Y%m%d-%H%M%S)"
  done
)
```

| Profile | Reference | Coverage | PE150 pairs per process | Approximate cumulative FASTQ writes |
|---|---:|---:|---:|---:|
| standard | 120 Mb | 20× | 8 million | 204 GB |
| sustained | 120 Mb | 80× | 32 million | 816 GB |

The estimates use 850 bytes per pair across 30 processes per profile.
Actual sizes depend on the headers. Plan for at least 35 GB free for the
longer run. The suite removes trial FASTQs after validation. Run standard
alone first if cumulative writes are a concern. The original large profile
changes reference size as well as depth.

RadiSeq-Bench v1.1 uses a private copy of its scripts for sustained and
shares the installed environment. Both runs use the same reference seed,
one warmup per tool and five shuffled rounds. With one CPU limit and five
tools the order seed 60278 places each tool in each position once across the
five measured rounds. Check experiment.json for the recorded schedule and
input hashes. RandomReadsMG uses its multithreaded seed setting. The five
entries include two RadiSeq builds. Inspect trials.csv and quality.csv for
counts, quality, insert sizes and output bytes before ranking. The suite
times each process through exit with that tool's usual output guarantees.

Compare wall time at equal reference size. For each tool and matched round,
divide the difference in emitted megabases by the difference in seconds
to estimate incremental Mbp/s. Check the spread across rounds. The slope
includes output costs and can change when writes exceed available cache.
Separate read-generation timing requires profiling. Use the standard and
sustained end-to-end rates as the primary results.

## Phase 11 · Sustained throughput diagnostic

From the repository root, use the same output filesystem as the five-tool
runs. Run on an idle 7700X with at least 30 GB of free space.

```bash
python3 tools/performance/phase11.py
```

The default uses up to 16 logical CPUs, a 96 MiB segment budget, 4096
fragments per job and automatic in-flight capacity. It uses RadiSeq-Bench
v1.1 in ~/Downloads/RadiSeq-Bench. Override with `--suite PATH` if needed.
The Linux native LTO builds require GCC, Make, Git, tar, Python, taskset,
AVX2 and AVX-512 support for the selected paths. The runner builds a clean
control and a traced copy from Git revision 2108be1 in a temporary directory.
The working tree and installed simulator remain untouched.

Both builds use the same synthetic 120 Mb reference and seed 424243.
The runner executes the control then the traced copy at 20× and reverses
that order at 80×. This is a diagnostic with one observation per condition.
Use the five-tool suite for rankings. Each trial includes all FASTQ writes,
close and commit through process exit. Outside the timer the harness checks
the manifest, target count, paired reads, reference identity and both mate
hashes. It removes each trial's FASTQs before the next process starts.
Expect about 56 GB cumulative FASTQ writes. For a shorter check, `--quick`
uses 36 Mb at 20× and 80×. The `--smoke` option uses 6 Mb at 2× and 8×.

### Reading the trace

The terminal and timing.csv summarize wall and CPU seconds. Compare base
and trace wall times for sensitivity to instrumentation and system noise.
The last column subtracts four times the 20× duration from the 80× duration.
This includes fixed costs and run noise. It cannot directly measure stalls.

- Only pipeline, close, commit and other_wall partition elapsed time.
  Close covers both concurrent calls. FASTQ sync is part of commit.
- Write spans the ordered R1 and R2 stream calls. Write CPU is the writer
  thread's CPU time in those calls. Write off CPU estimates the remaining
  time including blocked I/O and scheduler delays. It cannot identify a
  specific hardware or kernel cause.
- A busy writer, high credit wait and high worker pop time together are
  evidence that the output path limits dispatch. Large writer pop time
  means the writer often waits for generated blocks. Worker times are
  per-worker means. These measurements overlap and include scheduling.
- A large close or commit time with stable in-pipeline rates points to
  completion costs. Compare FASTQ sync separately before attributing time
  to synchronization. Other wall includes startup, preparation, publishing,
  instrumentation reports and shutdown.

The traced trial folders contain windows.csv, with consecutive groups of
128 paired blocks and the final remainder. Each row reports the combined
FASTQ bytes per elapsed window, including gaps between writes. The longest
pair is the slowest combined R1/R2 block write in milliseconds. Early and
late rates cover the first and last quarter of full windows, rounded down.
The first includes pipeline startup. Dirty and writeback counters from
/proc/vmstat are host-wide snapshots at window boundaries. Other jobs can
affect them. A blank field means unavailable. Neither logical FASTQ bytes
per second nor host cache counters measure physical device throughput.

## Phase 12 · Sustained output comparison

From the development checkout, run the following on the 7700X.

```bash
bash tools/performance/phase12.sh
```

This uses the installed RadiSeq-Bench v1.1 in ~/Downloads/RadiSeq-Bench
and the same filesystem as the earlier runs. Set SUITE if it is elsewhere.
The runner only invokes RadiSeq. It builds clean native GCC LTO snapshots,
checks short writes and cancellation paths, verifies paired replay, then
runs one warmup per configuration and four balanced timed rounds. Keep
30 GB free. At 120 Mb and 80×, 20 processes write around 450 GB in total.
The runner audits then deletes each trial's FASTQs. Output goes in a new
timestamped integration-results directory. No privileged operations or
changes to kernel settings are needed.

| Stage | Revision | Queue and slot limits on 16 CPUs | Paired plain output |
|---|---|---|---|
| control | 7ec6201 | 24 each | Standard streams with parallel close |
| deep | 7ec6201 | 96 each | Same writer and executable as control |
| fd | 3036be6 | 24 each | One block per writev per mate |
| batch | 3036be6 | 24 each | Up to 12 blocks per writev per mate |

All stages use the same 4096-fragment jobs, indexed quality, AVX2 reverse
complement, AVX-512 base calls, 96 MiB segment budget and durability
protocol. The segment budget excludes output buffers. The deep setting
can use substantially more memory. Its output queue and slot limit are set
in the generated trial parameters before timing. Generation and work queue
settings stay unchanged. The runner checks both hashes against the control
within each seed, verifies the reference, executable and selected modes,
and rejects mismatched counts.

Compare deep to control for buffering, fd to control for the descriptor
path, and batch to fd for grouping. Compare same-seed times alongside
medians and RSS. Each complete set of four timed rounds balances the order.
The system page cache and storage state can vary even with balanced order.
No winner is automatically selected.

For a small workflow check use `PROFILE=smoke REPEATS=1 bash tools/performance/phase12.sh`.
For shorter comparisons use PROFILE=quick (30 Mb, 10×) or PROFILE=standard
(120 Mb, 20×). Only the sustained profile reproduces the earlier 80× test.
CPUS defaults to 16, JOBS to 5 and REPEATS to 4. A lower CPU budget can
reduce the number of blocks per batch. Set RADISEQ_FASTQ_MODE to fd or
batch only to try those paths separately. Both use buffered filesystem I/O.
Single-end and one-CPU runs use buffer mode. With these experimental
selections, paired compressed or fused runs use finish.

### Review saved Phase 11 and 12 data

From the repository root run

```bash
python3 tools/performance/phase12_review.py
```

This reads the latest timestamped results containing timing.csv and
trials.csv for the respective phases. Override either directory with
`--p11 DIR` or `--p12 DIR`. No builds, simulations or FASTQ writes are
performed. The report checks recorded mate hashes within each matched
round, including warmups, and across phases for matching input digest,
seed and count. It does not rehash deleted FASTQs.

Median gain is the median of the per-round percentage changes. Savings
are baseline minus candidate wall milliseconds within a seed. Warmups are
excluded. Phase 11 windows are divided into up to four chronological groups
including the tail, so rates can differ slightly from the full-window
early/late summary. GB through is cumulative logical output. Max pair ms
covers the slowest pair of block writes in a group. Dirty/limit is the
median sampled ratio of host dirty pages to the kernel dirty threshold.
Writeback MiB is the largest sampled value. These are system-wide snapshots.
They cannot identify a device bottleneck by themselves. The filesystem
type is queried at review time, which may differ if results were moved.

## Phase 13 · Does reservation reduce end-to-end write time?

Run from the repository root on the original Linux benchmark host.

```bash
python3 tools/performance/phase13.py --p12 integration-results/phase12-20261220-231450
```

Omit --p12 to use the latest Phase 12 directory. The runner needs the original
experiment.json, trials.csv, synthetic.fa and fragments.txt plus the same
CPU affinity, data files and RadiSeq-Bench v1.1 installation. Use --suite
to override ~/Downloads/RadiSeq-Bench. Each invocation rebuilds a temporary
native LTO copy of 3036be6. Its C++ instrumentation exists only inside the
temporary source tree. The runner uses no elevated privileges, leaves
system writeback settings alone and keeps the original results intact.

The default replays the first timed seed once per path on the same filesystem.
For the sustained experiment, allow 30 GB free for one trial and approximately
67.5 GB total FASTQ writes. No warmups run. This single three-way comparison
can reveal where time moved. It cannot establish a speed ranking. If needed,
--rounds 3 rotates positions over the first three timed seeds and writes
approximately 202.5 GB in total. Output files are hashed outside the timer
and deleted after each process. SHA-256 values for both mates and lengths
must match the previously audited Phase 12 output. The original structural
audit can therefore be reused.

| Mode | What changes |
|---|---|
| finish | Phase 12 stream writer with parallel close |
| fd | Original file descriptor and one writev per mate per block |
| reserve | Same fd path with space reserved on each empty partial file |

The reservation uses Linux fallocate with FALLOC_FL_KEEP_SIZE and half
the prior total FASTQ size per mate. This is specific to matched, equal-size
paired outputs. The runner verifies the logical files remain empty at
reservation and checks their final sizes and hashes. Unsupported reservations
fail explicitly. Allocation time counts toward wall time. The normal close,
file synchronization and transaction protocol are preserved.

Read timing.csv and each trial's windows.csv in the new Phase 13 directory.

- Compare reserve with fd for preallocation. Compare fd with finish for the
  existing descriptor path. Use wall_s as the end-to-end measurement.
- r1_close_s and r2_close_s are the two actual seal durations. They overlap.
  r2_dispatch_s measures submission through pool task entry. close_s spans
  both calls and the wait for the second task. r1_sync_s and r2_sync_s
  measure the file synchronization calls inside commit_s. tail_s covers
  pipeline end through commit, including publishing links and intervening
  work. Do not add these durations together.
- Each Q window covers roughly one quarter of the output bytes. Logical
  GB/s uses accepted FASTQ bytes per elapsed interval. Device GB/s uses
  deltas in Linux /proc/diskstats field 7 after the device name for the
  output filesystem's major and minor numbers, in 512-byte sectors.
  tail_device_GB measures sectors written between pipeline end and commit
  completion. These counters include other I/O on the same device and can
  reflect a partition or virtual volume. Missing or decreasing counters are
  reported as unavailable. They cannot establish a physical SSD ceiling.
- Linux references for [device statistics](https://docs.kernel.org/admin-guide/iostats.html),
  [sector units](https://docs.kernel.org/block/stat.html) and
  [space reservation](https://man7.org/linux/man-pages/man2/fallocate.2.html).

## Phase 14 · Compare process exit and FASTQ synchronization

From the repository root, run

```bash
python3 tools/performance/phase14.py --p12 integration-results/phase12-20261220-231450
```

Omit `--p12` for the most recent Phase 12 directory. The script expects
the original CPU allocation and an installed RadiSeq-Bench v1.1 in
`~/Downloads/RadiSeq-Bench`. Use `--suite` to specify a different installation.
It builds the uninstrumented Phase 12 control at 7ec6201 with GCC native
LTO and the `finish` writer. It reuses the installed NGSNGS executable,
the two original empirical models and the saved Phase 12 inputs.

By default two matched seeds run in opposite orders with no warmup.
At 80× this writes about 92 GB total. Allow 30 GB free for one trial.
Use `--rounds 1` for a single pair of runs or `--rounds 4` for all four
saved timed seeds, about 46 GB or 184 GB respectively. Only these two tools
run. The script copies the reference, index and fragment weights to a fresh
results directory and removes each temporary payload after checking it.

Each process gives both measurements. Read `trials.csv` and `summary.csv`
in the printed directory. Both rates use observed PE150 bases in millions.

| Column | What it measures |
|---|---|
| wall_s, mbps | Suite timer through process exit, directly comparable in definition to the earlier five-tool runs |
| synced_s, synced_mbps | Elapsed time through a successful [fsync](https://man7.org/linux/man-pages/man2/fsync.2.html) of R1, R2 and their containing directory, in that order |
| added_s | Difference between the clocks, including log handling, locating and reopening the files, synchronization and closing descriptors |
| r1_sync_s, r2_sync_s, dir_sync_s | Individual post-exit fsync calls in each trial |
| cpu_s, mean_cores, maxrss_mib | Simulator resource use through exit |

The second clock starts just outside the suite timer. It measures the
cost of a common output check. Both tools retain their internal writes
and close behavior. Reopening files cannot prove how a tool handled an
earlier write failure or establish equivalent crash recovery. No system-wide
flush or cache drop is issued. The first NGSNGS process log records the
linked HTSlib version.

The full FASTQ audit, sampled pair orientation and SHA-256 checks run
after both clocks stop. Exact pair counts and matching mate IDs are required
for each tool. RadiSeq must reproduce both saved Phase 12 digests and the
requested manifest settings. NGSNGS digests describe its own outputs.
The two simulators use different models and emit different byte counts.
Report both endpoints and use the paired times to assess sensitivity to the
timing rule. A few diagnostic runs cannot establish a speed record.

### Repeat Phase 14 on a second filesystem

Identify an already mounted, writable data volume with at least 30 GB free
for the sustained profile. Check the device and mount point yourself.
The runner checks for a different filesystem device ID. Two partitions
of one physical SSD can also have different IDs.

```bash
lsblk -o NAME,MODEL,SIZE,FSTYPE,FSAVAIL,MOUNTPOINTS
python3 tools/performance/phase14.py --p12 integration-results/phase12-20261220-231450 \
    --output-parent /path/to/existing/writable/directory
```

The new results directory, copied inputs and temporary FASTQs go to the
selected volume. The executable builds beside the saved Phase 12 directory.
The original results stay in place. The default without this option still
runs the comparison on the original filesystem. Allow about 92 GB of total
FASTQ writes for the default two rounds. A different host filesystem can
change performance along with the drive.

## Phase 15 · Plain FASTQ and two gzip writers

Run from the repository root with your existing RadiSeq-Bench v1.1 installation.

```bash
bash tools/performance/phase15.sh
```

The default quick screen builds native LTO and runs one matched round of
plain, serial gzip and parallel gzip. Only RadiSeq runs. It uses up to 16
logical CPUs, a 30 Mb synthetic reference at 10×, one million PE150 pairs,
the existing HiSeq2500 v150 model and gzip level 3. Allow 2 GB free.
For a repeated comparison with rotated order, run

```bash
bash tools/performance/phase15.sh --warmup --rounds 3
```

Use `--level 1` to try faster compression on both gzip modes, or
`--profile smoke` for a small correctness check. The 20× standard and
80× sustained profiles are much slower with serial gzip. Allow 10 GB and
30 GB free respectively. The benchmark uses the same CPU affinity, AVX-512
base calls, AVX2 reverse complements, indexed quality sampling, 96 MiB
segment budget and 4,096 fragments per job across modes. Set `SUITE` for
an alternate installation or `JOBS` for build parallelism. The benchmark
requires at least six logical CPUs and the earlier 7700X SIMD features.
The compressor itself has no SIMD requirement.

Each timed process includes startup, writing, closing and commit. Decoding
and validation follow process exit. The runner audits plain FASTQ structure,
mate pairing and sampled alignment. It reads both compressed mates to EOF
and requires matching decoded byte counts and SHA-256 hashes for each seed.
It removes the FASTQs after checking, leaving commands, manifests, audits,
logs, trials.csv and summary.csv under integration-results/phase15-*.
Throughput uses simulated bases per wall second. The size percentage uses
the original FASTQ byte count. A single round is for screening.

### Use parallel gzip outside the benchmark

Keep `compress_output = True` in the parameter file, set
`gzip_compression_level` to a value from 0 through 9, and run

```bash
RADISEQ_FASTQ_MODE=parallel-gzip ./objects-native/lto/RadiSeq parameters.txt
```

The existing read workers compress complete jobs with private zlib state.
At a total thread budget of 16 there are 12 such workers. Each keeps a
reusable scratch buffer in addition to the bounded output slots. The
segment memory budget applies to genome segments only. The chosen writer
is recorded in the manifest's `fastq_mode` field. A single read worker
falls back to the original stream. Requesting parallel gzip while disabling
compression is an error. The separate INDUCE-seq output path is unchanged.

The resulting .fastq.gz files contain multiple gzip members. GNU gzip and
Python gzip read the full output. A decoder that stops after its first
member will return incomplete data. For such consumers leave
`RADISEQ_FASTQ_MODE` unset to keep the original single stream. Compare
decoded bytes across writers because compressed bytes and file sizes differ.
