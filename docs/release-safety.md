# Output safety and replay

[Run a simulation](../README.md) · [Parameter guide](simulation-modes.md)

## Recognizing a completed run

Use a new `output_directory_path` for each run. Check that RadiSeq exited successfully
and that `simulation_manifest.json` contains `"status": "complete"` before consuming any
FASTQs or truth data. This also applies when `make_summary_report = False`.

RadiSeq takes a directory lock (`.radiseq.lock`), writes to a private
`.radiseq-stage-XXXXXX` directory and checks that all output files close successfully.
It refuses existing output names and a pre-existing `temp` directory. It publishes the
files individually with hard links, synchronizes the directory and publishes the
manifest last. The filesystem must support hard links and file and directory sync.
Publication of the whole directory is not atomic.

If a job is interrupted, ordinary cancellation removes the job's own staged files and
lock. A crash or forced termination can leave partial results. Inspect the lock's
`owner.txt`, the process ID and start time, and check with anyone else using the
directory before moving files. Keep incomplete results separate and rerun in a fresh
directory. RadiSeq cannot resume an interrupted job.

## Reproducing a run

- Archive the input files, executable or source revision, build flags and manifest.
  The manifest records input paths and SHA-256 digests, selected cell IDs, read counts
  and output sizes. It does not hash the FASTQs. A binary digest identifies a build,
  which can differ even for the same source revision.
- If `random_seed = 0`, use the recorded `effective_seed` to repeat the draw.
  Keep the same settings, including `fragments_per_job` and the quality sampler,
  and leave `preserve_block_order = True` for reproducible WGS ordering.
- Compare decoded FASTQs when switching gzip modes. Compression settings can change
  file bytes while preserving the sequence, quality and order of every read.
  See [CPU and output choices](maintenance.md#cpu-paths).

## Reference checks

For runs that read FASTA, RadiSeq scans the source and records its raw-file SHA-256,
record IDs, lengths, and ordered chromosome copies. Keep inputs unchanged during the run.
An SDD size list alone cannot distinguish swapped chromosomes of equal length.

| `sdd_reference_length_policy` | Record and length checks |
| --- | --- |
| `exact` | Require the expected FASTA record count and all per-copy lengths to match |
| `tolerance` (default) | Check each chromosome against `acceptable_difference_in_seq_length_percent` (default 10). Warn about unused trailing records |

Both policies reject lesions outside the actual chromosome. RadiSeq never rescales
coordinates to fit a shorter sequence. A backbone break at the terminal boundary
does not split the chromosome. INDUCE truth-only runs check model bounds without FASTA.

## Mutation replay

Keep the original mutation JSON, FASTA and copy layout together. A mismatching
`reference_identity` stops replay before edits are applied. Even changes to FASTA
headers, case or line wrapping change the digest.

Older JSON files may lack an identity. RadiSeq warns and allows these by default.
Set `require_reference_identity = True` to reject them. A new JSON produced by
replaying an older file identifies the reference used for that replay. It cannot
establish which reference was used originally.

## INDUCE cache

Leave `induce_seq_genome_fasta_path` empty for a temporary reference. For a persistent
cache, specify a new path and keep both files together, for example `genome.fa` and
`genome.fa.radiseq.json`. The sidecar records the cache digest and source identity.
The cache is independent of output publication and can survive an interrupted run.

RadiSeq verifies the cache, layout and source identity on reuse. If the source FASTA
is missing, a valid cache and sidecar can still be used with a warning. If either file
was modified, is incompatible, or the sidecar is absent, choose a fresh cache path and
rebuild from the original FASTA.
