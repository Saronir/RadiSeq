# Changelog

## Unreleased

### Running RadiSeq

- The command remains `./RadiSeq parameters.txt`. Linux builds use C++17 threads,
  zlib and OpenSSL development headers. A separate OpenMP runtime is no longer required.
- Bundled data is discovered next to the executable. `RADISEQ_DATA_DIR` overrides
  that location. The [small example](README.md#build-and-try-the-example) includes
  both the reference and damage inputs.
- [Explicit protocol and model switches](docs/simulation-modes.md) support WGS
  controls and MutaGen runs without an SDD. Legacy files can still infer the mode.
  Generation can use either short indels or structural variants independently.
- WGS uses a shared reference, per-cell edits, bounded queues and one worker pool.
  `total_thread_budget` caps threads, including the coordinator. Optional
  [CPU and writer controls](docs/maintenance.md#cpu-paths) include parallel gzip.
- Completed runs include [a manifest](docs/release-safety.md) with input digests,
  effective seed, selected cells and output sizes. Existing output files are protected.
  Use a fresh output directory for each run.

### Changes that can affect results

- FASTQs use Phred+33. Read IDs include record indices and bulk cell indices.
  Tools that parse old names or assume a different quality offset need review.
- Cell sampling, bulk allocation, indel placement, GC weighting of partial bins,
  MDA starts and job-local random streams can change results at the same seed.
  Fragment generation has bounded retries and fails by default on missed fragments.
- SDD processing checks lengths per chromosome, accounts for strand orientation
  when applying breaks and lesions, and retains the final nonempty segment.
- INDUCE uses chromosome-local offsets when extracting sequences. Zero-weight
  fragment lengths are skipped at cumulative probability boundaries.
- Mutation replay checks reference identity when present. Old files without identity
  warn by default. Persistent INDUCE caches require a sidecar, so choose a new path
  to rebuild an older cache. See [replay and cache behavior](docs/release-safety.md).
- `maximum_errors_in_reads` and `max_fraction_unknown_bases_in_reads` are accepted
  legacy names. The read generator does not enforce those cutoffs.

### Maintenance

- Split run preparation, scheduling, read generation and output ownership into
  smaller functions. The [maintainer guide](docs/maintenance.md) explains random
  number consumption, SIMD comparisons and the scalar checks.
- Errors parsing parameter values include source location. The bundled example now
  uses distinct FASTA IDs and matching SDD lengths. Reference allocation accounts
  for the headers and terminators of short records.
- The text report `mutations.txt` omits process-specific addresses from its opening
  and closing messages. The mutation table columns are unchanged.
- Added a repeatable example test, [integration checks](tests/integration/README.md)
  and [synthetic validation reports](tests/validation/README.md).
