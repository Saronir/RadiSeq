# WGS performance log

Base revision `cfd7a2c3a839642b575427012d50453721ff1394` on `radiseq-3.0-dev`.

## Phase 1 · Build variants and CPU profiling

- Keep the normal build and its flags. Isolate portable GCC -O3, native,
  native with link-time optimization, and gprof binaries in separate directories.
- Disable floating-point contraction for native builds. Keep RNG algorithms,
  seed assignment and probability tables unchanged.
- Use gprof only for attribution. Exclude instrumentation from throughput results.

## Phase 2a · FASTQ quality encoding

- Capture the quality length, grow each destination once and convert contiguous
  Phred scores to ASCII in place. Preserve one newline per FASTQ record.

## Phase 2b · Reuse read templates

- Refill per-worker, per-mate strings from the immutable segment. Swap the
  reverse complement with a separate reusable buffer. Keep the original
  template bounds, orientation decisions, artifacts and indel processing.

## Phase 2c · Reuse read identifiers

- Build the shared chromosome and segment prefix once per job. Append the
  decimal fragment index with C++17 to_chars using a buffer large enough
  for any signed fragment count. Keep mate suffixes and record order unchanged.

## Phase 2c decision · Restore the phase 2b implementation

The ID experiment lost three of five paired rounds to the template buffer
build, with a 1.20% lower median. The small difference could reflect noise.
Retain the original ID code for simplicity. Commit f21282c remains an
experiment in the six-build script. The checked-out engine matches 137c57d.
