#!/usr/bin/env python3
"""Keep simple short insertions and deletions while excluding SNPs and SVs.

Input should normally be normalized and split with ``bcftools norm -m -any``.
The VCF header is preserved. A record is retained only when it has one simple,
non-symbolic ALT allele and ``abs(len(ALT) - len(REF))`` is within the requested
inclusive size range.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path
from typing import TextIO


def open_text(path: str) -> TextIO:
    if path == "-":
        return sys.stdin
    file_path = Path(path)
    if file_path.suffix == ".gz":
        return gzip.open(file_path, "rt", encoding="utf-8")
    return file_path.open("r", encoding="utf-8")


def is_symbolic_or_breakend(alt: str) -> bool:
    return (
        alt in {"*", ".", "<*>"}
        or alt.startswith("<")
        or "[" in alt
        or "]" in alt
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", nargs="?", default="-")
    parser.add_argument("--min-size", type=int, default=1)
    parser.add_argument("--max-size", type=int, default=100)
    args = parser.parse_args()

    if args.min_size < 1:
        parser.error("--min-size must be at least 1")
    if args.max_size < args.min_size:
        parser.error("--max-size must be greater than or equal to --min-size")

    kept = 0
    removed_snv_or_mnp = 0
    removed_symbolic = 0
    removed_size = 0
    removed_multiallelic = 0
    malformed = 0

    with open_text(args.input) as handle:
        for line in handle:
            if line.startswith("#"):
                sys.stdout.write(line)
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                malformed += 1
                continue

            ref = fields[3]
            alt_field = fields[4]
            alts = alt_field.split(",")
            if len(alts) != 1:
                removed_multiallelic += 1
                continue

            alt = alts[0]
            if is_symbolic_or_breakend(alt):
                removed_symbolic += 1
                continue

            difference = abs(len(alt) - len(ref))
            if difference == 0:
                removed_snv_or_mnp += 1
                continue
            if difference < args.min_size or difference > args.max_size:
                removed_size += 1
                continue

            sys.stdout.write(line)
            kept += 1

    print(
        "Short-indel filter: "
        f"kept={kept} "
        f"removed_snv_or_mnp={removed_snv_or_mnp} "
        f"removed_symbolic={removed_symbolic} "
        f"removed_size={removed_size} "
        f"removed_multiallelic={removed_multiallelic} "
        f"malformed={malformed}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
