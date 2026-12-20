#!/usr/bin/env python3
"""Filter a VCF to structural variants only.

The script preserves the VCF header and removes:
  * SNVs and MNPs;
  * indels smaller than --min-size;
  * records whose SVTYPE is not in --allowed-types.

BND and TRA records are retained without a size requirement because a simple
SVLEN is usually not meaningful for inter-breakpoint events.
"""

from __future__ import annotations

import argparse
import gzip
import math
import re
import sys
from pathlib import Path
from typing import TextIO

BND_RE = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")


def open_text(path: str) -> TextIO:
    if path == "-":
        return sys.stdin
    file_path = Path(path)
    if file_path.suffix == ".gz":
        return gzip.open(file_path, "rt", encoding="utf-8")
    return file_path.open("r", encoding="utf-8")


def parse_info(text: str) -> dict[str, str]:
    info: dict[str, str] = {}
    if text in {"", "."}:
        return info
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        elif item:
            info[item] = "1"
    return info


def parse_number_list(value: str | None) -> list[float]:
    if value is None or value in {"", "."}:
        return []
    output: list[float] = []
    for item in value.split(","):
        try:
            number = float(item)
        except ValueError:
            continue
        if not math.isnan(number):
            output.append(number)
    return output


def infer_svtype(ref: str, alt: str, info: dict[str, str]) -> str | None:
    explicit = info.get("SVTYPE", "").upper()
    if explicit:
        return explicit
    if BND_RE.search(alt):
        return "BND"
    if alt.startswith("<") and alt.endswith(">"):
        return alt[1:-1].split(":", 1)[0].upper()
    if len(ref) > len(alt):
        return "DEL"
    if len(alt) > len(ref):
        return "INS"
    return None


def event_size(pos: int, ref: str, alt: str, info: dict[str, str]) -> int | None:
    svlens = parse_number_list(info.get("SVLEN"))
    if svlens:
        return int(max(abs(value) for value in svlens))

    end_values = parse_number_list(info.get("END"))
    if end_values:
        return int(max(abs(value - pos) + 1 for value in end_values))

    if not BND_RE.search(alt) and not (alt.startswith("<") and alt.endswith(">")):
        return abs(len(alt) - len(ref))

    return None


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", nargs="?", default="-")
    parser.add_argument("--min-size", type=int, default=50)
    parser.add_argument(
        "--allowed-types",
        default="DEL,DUP,INV,INS,BND,TRA",
        help="Comma-separated SVTYPE values",
    )
    parser.add_argument("--min-qual", type=float, default=0.0)
    parser.add_argument("--pass-only", action="store_true")
    args = parser.parse_args()

    if args.min_size < 1:
        parser.error("--min-size must be at least 1")

    allowed = {
        item.strip().upper()
        for item in args.allowed_types.split(",")
        if item.strip()
    }
    if not allowed:
        parser.error("--allowed-types must contain at least one type")

    kept = 0
    removed_small = 0
    removed_type = 0
    removed_quality = 0
    removed_filter = 0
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

            chrom, pos_text, identifier, ref, alt, qual_text, filt, info_text = fields[:8]
            try:
                pos = int(pos_text)
            except ValueError:
                malformed += 1
                continue

            try:
                qual = 0.0 if qual_text in {"", "."} else float(qual_text)
            except ValueError:
                qual = 0.0

            if qual < args.min_qual:
                removed_quality += 1
                continue

            if args.pass_only and filt not in {"PASS", "."}:
                removed_filter += 1
                continue

            info = parse_info(info_text)
            svtype = infer_svtype(ref, alt, info)
            if svtype is None or svtype not in allowed:
                removed_type += 1
                continue

            if svtype not in {"BND", "TRA"}:
                size = event_size(pos, ref, alt, info)
                if size is None or size < args.min_size:
                    removed_small += 1
                    continue

            sys.stdout.write(line)
            kept += 1

    print(
        "SV filter: "
        f"kept={kept} "
        f"removed_type={removed_type} "
        f"removed_small={removed_small} "
        f"removed_quality={removed_quality} "
        f"removed_filter={removed_filter} "
        f"malformed={malformed}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
