# Maintaining RadiSeq

[First run](../README.md) · [Parameter guide](simulation-modes.md) · [Reproducibility](release-safety.md)

## Where to start

The bundled [nlohmann/json header](../include/json.hpp) is third-party code. Keep
changes to it separate from changes to RadiSeq.

Follow a run from [`main`](../source/radiSeqSimulator.cpp). It resolves the inputs,
creates one pool and output transaction, then dispatches to INDUCE or WGS.
For WGS, `select_cells` chooses biological IDs. `prepare_mutated_cells` and
`prepare_damaged_cells` build the inputs that the sequencer will consume.

| Change | Start here | Invariant |
| --- | --- | --- |
| Parameters | [Parser](../source/parameter_handler.cpp), [configuration](../include/parameter_handler.h) | Check default, user and INDUCE overlay precedence and legacy inference |
| Reference or SDD | [FASTA](../source/fastafile_handler.cpp), [SDD](../source/sddfile_handler.cpp), [edit maps](../include/genome_edit_map.h) | Retain copy order, strand orientation and the last nonempty fragment |
| Mutation replay | [Mutation input](../source/mutationfile_handler.cpp), [reference identity](../source/run_integrity.cpp) | Check identity before applying coordinates |
| INDUCE | [Break, Blunt and Fragment](../source/induce_seq.cpp) | Distinguish local positions, cumulative offsets and strand when extracting a read |
| WGS scheduling | [SequencingEngine](../source/sequencing.cpp), [ThreadPool](../include/thread_pool.h) | Keep each job's random stream independent of worker selection |
| Output and failure | [FASTQ writer](../include/fastq_writer.h), [RunTransaction](../source/run_integrity.cpp) | Close successfully before publication. Publish the manifest last |

## How WGS moves data

1. `load_segments` reserves bytes for each segment before loading it. Jobs that share
   the segment keep its memory reservation alive until the last user releases it.
2. `dispatch` assigns numbered jobs and limits the number in flight. Each read worker
   owns its ART state and borrows a reusable output buffer for each job.
3. `write_blocks` collects completed blocks, waits for missing earlier blocks when
   ordering is enabled, and returns buffers and credits after their last use.
4. `CellPipeline::fail` closes the queues and wakes waiters. Join every task before
   destroying the objects it references. A one-slot queue is a useful deadlock test.

The inline and fused paths reuse the same read-generation logic. The fused path
limits each dispatch wave to what can fit in the output queue since the coordinator
must also drain it.

## Resource controls

For a job scheduler, set `total_thread_budget` to the CPU allocation. This counts
the coordinator. Leave the remaining settings at their defaults unless a measurement
or a failed allocation warrants a change.

| WGS budget | Work division |
| --- | --- |
| 0 (legacy) | `number_of_threads` read workers, three helpers and a coordinator |
| 1 | Everything runs inline |
| 2–4 | Coordinator handles loading, dispatch and output. Remaining threads generate reads |
| 5 or more | Coordinator, three helpers and `total_thread_budget - 4` read workers |

INDUCE uses its own pipeline. At a zero budget it treats `number_of_threads` as
the total. During setup the pool can also perform work outside read generation.

| WGS setting | Default | Effect |
| --- | --- | --- |
| `fragments_per_job` | 4096 | Changes job boundaries and therefore fixed-seed draws |
| `segment_queue_capacity` | 2 | Maximum number of queued segments |
| `segment_memory_budget_mib` | 512 | Bounds live segment payload, excluding output buffers and other memory. Zero removes this limit |
| `work_queue_capacity`, `output_queue_capacity` | 0 | Each defaults to twice the read worker count |
| `max_inflight_blocks` | 0 | Limits outstanding jobs and buffers, also twice the read worker count by default |
| `preserve_block_order` | True | False permits completion-order writes where supported |
| `max_attempts_per_fragment` | 10000 | Caps attempts to generate a usable fragment |
| `maximum_fraction_failed_fragments` | 0 | Fail the run if the fraction exceeds this value |
| `mutation_edit_maps`, `sdd_edit_maps` | True | False materializes intermediate sequence files for comparison |

## CPU paths

Leave the environment variables unset for ordinary runs. Explicit CPU selections
are useful for regression tests on supported hardware.

- [`BulkMT`](../include/read_rng.h) updates the MT19937 state in `twist`. Then `temper`
  mixes each 32-bit word with shifted copies using XOR. The two AND masks select
  which bits can change. Each word can be tempered independently. A refill may
  prepare more words than a caller needs, so advance only by the number consumed.
- [`ThresholdBlock::sample`](../include/quality_sampler.h) finds the first cumulative
  threshold greater than or equal to a draw. AVX2 compares one draw against eight
  keys. For keys 3, 5, 8, 12, … and draw 8, the first two keys are too small.
  Inverting those comparison bits makes bit 2 the first hit. Counting trailing
  zeros gives index 2. If all eight miss, continue to the next block.
- [Quality sampling](../source/quality_sampler.cpp) uses `RADISEQ_QUALITY_SAMPLER`.
  `auto` selects `indexed`. `binary` is a useful scalar reference. `avx2` searches
  thresholds within one cycle, while `simd256` and `simd512` handle 8 and 16 cycles
  together. `alias` changes how random draws map to scores, so avoid it for byte replay.
- [Base calls](../source/base_call.cpp) use `RADISEQ_BASE_CALL`. `auto` tries `avx2`,
  then `bulk`. Use `scalar` for the standard MT engine. `avx512` is opt-in.
  [Reverse complement](../source/reverse_complement.cpp) uses
  `RADISEQ_REVERSE_COMPLEMENT`. `auto` tries `avx2`, `avx512` and `scalar` in order.

`RADISEQ_FASTQ_MODE` normally resolves to `buffer`. For plain paired WGS with
a budget of at least five, `finish` overlaps closing the two files. `split`, `fd`
and `batch` are alternative writer strategies with fallbacks for smaller budgets
and incompatible formats. `parallel-gzip` requires `compress_output = True`.
It uses existing read workers to compress blocks, falling back to `buffer` for one
worker. Its files contain concatenated gzip members. Check that downstream tools read
through the last member before enabling it.

## Building and checking a change

`make -j4` builds the standard executables. For host-specific testing,
`make -f Makefile.native PERF=native -j4` builds `objects-native/native/RadiSeq`.
Set `RADISEQ_DATA_DIR="$PWD/radiSeqData"` when launching that binary from the
repository root. Other build directories use `PERF=portable`, `lto` or `profile`.
Keep compiler and sanitizer configurations in separate builds.

| Scope | Command or guide |
| --- | --- |
| First run, engine, edit maps, random streams, SIMD, FASTQ buffers | `make test` |
| Configuration, replay, INDUCE, failed runs | [Integration checks](../tests/integration/README.md) |
| Multi-mode synthetic reports, optional alignment and calling | [Validation suite](../tests/validation/README.md) |
| Compiler and sanitizer matrix | [Linux CI](../.github/workflows/ci.yml) |
| Historical performance experiments | [Benchmark scripts](../tools/performance/README.md) |

When changing an optimized path, compare it with its scalar implementation and
check complete fixed-seed outputs. Measure end-to-end wall time and memory alongside
the kernel benchmark. A faster kernel may have little impact on a run dominated by I/O.
