#!/usr/bin/env python3
"""Create IGV batch files for structural variants and short indels."""

from __future__ import annotations

import argparse
import gzip
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, TextIO

BND_RE = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")


@dataclass(frozen=True)
class StructuralVariant:
    qual: float
    chrom: str
    pos: int
    identifier: str
    svtype: str
    end: int | None
    svlen: int | None
    mate_chrom: str | None
    mate_pos: int | None


@dataclass(frozen=True)
class ShortIndel:
    qual: float
    chrom: str
    pos: int
    identifier: str
    ref: str
    alt: str
    indel_type: str
    size: int


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def parse_info(text: str) -> dict[str, str]:
    result: dict[str, str] = {}
    if text in {"", "."}:
        return result
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
        elif item:
            result[item] = "1"
    return result


def first_int(value: str | None) -> int | None:
    if value is None or value in {"", "."}:
        return None
    for token in value.split(","):
        try:
            return int(float(token))
        except ValueError:
            continue
    return None


def parse_quality(value: str) -> float:
    try:
        quality = 0.0 if value in {"", "."} else float(value)
    except ValueError:
        return 0.0
    return 0.0 if math.isnan(quality) else quality


def parse_structural_variants(path: Path | None) -> list[StructuralVariant]:
    if path is None:
        return []
    variants: list[StructuralVariant] = []
    with open_text(path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            chrom, pos_text, identifier, _ref, alt, qual_text, _filt, info_text = fields[:8]
            try:
                pos = int(pos_text)
            except ValueError:
                continue

            info = parse_info(info_text)
            svtype = info.get("SVTYPE", "BND" if BND_RE.search(alt) else "SV").upper()
            end = first_int(info.get("END"))
            svlen_value = first_int(info.get("SVLEN"))
            svlen = abs(svlen_value) if svlen_value is not None else None
            mate_chrom = info.get("CHR2")
            mate_pos = first_int(info.get("POS2"))

            match = BND_RE.search(alt)
            if match:
                mate_chrom = mate_chrom or match.group(1)
                mate_pos = mate_pos or int(match.group(2))
            if end is None and mate_chrom in {None, chrom} and mate_pos is not None:
                end = mate_pos

            variants.append(
                StructuralVariant(
                    qual=parse_quality(qual_text),
                    chrom=chrom,
                    pos=pos,
                    identifier=identifier,
                    svtype=svtype,
                    end=end,
                    svlen=svlen,
                    mate_chrom=mate_chrom,
                    mate_pos=mate_pos,
                )
            )
    variants.sort(key=lambda item: (-item.qual, item.chrom, item.pos, item.svtype))
    return variants


def parse_short_indels(path: Path | None) -> list[ShortIndel]:
    if path is None:
        return []
    variants: list[ShortIndel] = []
    with open_text(path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            chrom, pos_text, identifier, ref, alt, qual_text = fields[:6]
            if "," in alt or alt.startswith("<") or "[" in alt or "]" in alt:
                continue
            try:
                pos = int(pos_text)
            except ValueError:
                continue
            signed_size = len(alt) - len(ref)
            if signed_size == 0:
                continue
            variants.append(
                ShortIndel(
                    qual=parse_quality(qual_text),
                    chrom=chrom,
                    pos=pos,
                    identifier=identifier,
                    ref=ref,
                    alt=alt,
                    indel_type="INS" if signed_size > 0 else "DEL",
                    size=abs(signed_size),
                )
            )
    variants.sort(key=lambda item: (-item.qual, item.chrom, item.pos, item.indel_type))
    return variants


def ensure_no_spaces(paths: Iterable[Path]) -> None:
    for path in paths:
        if " " in str(path):
            raise SystemExit(
                f"IGV batch commands are space-delimited; move files to paths without spaces: {path}"
            )


def require_file(path: Path) -> None:
    if not path.is_file() or path.stat().st_size == 0:
        raise SystemExit(f"Required IGV input is missing or empty: {path}")


def region(chrom: str, pos: int, flank: int) -> str:
    return f"{chrom}:{max(1, pos - flank)}-{pos + flank}"


def primary_sv_locus(sv: StructuralVariant, flank: int, max_span_view: int) -> str:
    if (
        sv.end is not None
        and sv.end >= sv.pos
        and sv.chrom == (sv.mate_chrom or sv.chrom)
        and (sv.end - sv.pos) <= max_span_view
        and sv.svtype not in {"BND", "TRA"}
    ):
        return f"{sv.chrom}:{max(1, sv.pos - flank)}-{sv.end + flank}"
    return region(sv.chrom, sv.pos, flank)


def load_lines(
    reference: Path,
    bams: list[Path],
    sv_vcf: Path | None,
    indel_vcf: Path | None,
    color_by: str,
    group_merged: bool,
) -> list[str]:
    lines = ["new", f"genome {reference}"]
    for bam in bams:
        lines.append(f"load {bam} index={bam}.bai")
    if sv_vcf is not None:
        lines.append(f"load {sv_vcf} index={sv_vcf}.tbi")
    if indel_vcf is not None:
        lines.append(f"load {indel_vcf} index={indel_vcf}.tbi")
    lines.append("viewaspairs")
    if group_merged:
        lines.append("group SAMPLE")
    lines.extend([f"colorBy {color_by}", "maxPanelHeight 1500"])
    return lines


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--bam", required=True, type=Path)
    parser.add_argument("--bam-list", required=True, type=Path)
    parser.add_argument("--sv-vcf", type=Path)
    parser.add_argument("--indel-vcf", type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--max-sv-loci", type=int, default=100)
    parser.add_argument("--max-indel-loci", type=int, default=100)
    parser.add_argument("--sv-flank", type=int, default=500)
    parser.add_argument("--indel-flank", type=int, default=100)
    parser.add_argument("--max-span-view", type=int, default=50000)
    parser.add_argument("--color-by", default="PAIR_ORIENTATION")
    args = parser.parse_args()

    if args.sv_vcf is None and args.indel_vcf is None:
        raise SystemExit("At least one of --sv-vcf or --indel-vcf is required")

    reference = args.reference.resolve()
    merged_bam = args.bam.resolve()
    bam_list = args.bam_list.resolve()
    sv_vcf = args.sv_vcf.resolve() if args.sv_vcf else None
    indel_vcf = args.indel_vcf.resolve() if args.indel_vcf else None
    output_dir = args.output_dir.resolve()
    snapshot_dir = output_dir / "snapshots"

    require_file(reference)
    require_file(merged_bam)
    require_file(Path(f"{merged_bam}.bai"))
    require_file(bam_list)
    if sv_vcf is not None:
        require_file(sv_vcf)
        require_file(Path(f"{sv_vcf}.tbi"))
    if indel_vcf is not None:
        require_file(indel_vcf)
        require_file(Path(f"{indel_vcf}.tbi"))

    individual_bams = [
        Path(line.strip()).resolve()
        for line in bam_list.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    if not individual_bams:
        raise SystemExit(f"BAM list is empty: {bam_list}")
    for bam in individual_bams:
        require_file(bam)
        require_file(Path(f"{bam}.bai"))

    check_paths = [reference, merged_bam, bam_list, output_dir, *individual_bams]
    if sv_vcf is not None:
        check_paths.append(sv_vcf)
    if indel_vcf is not None:
        check_paths.append(indel_vcf)
    ensure_no_spaces(check_paths)

    output_dir.mkdir(parents=True, exist_ok=True)
    snapshot_dir.mkdir(parents=True, exist_ok=True)

    svs = parse_structural_variants(sv_vcf)[: max(args.max_sv_loci, 0)]
    indels = parse_short_indels(indel_vcf)[: max(args.max_indel_loci, 0)]

    first_locus = None
    if svs:
        first_locus = primary_sv_locus(svs[0], args.sv_flank, args.max_span_view)
    elif indels:
        first_locus = region(indels[0].chrom, indels[0].pos, args.indel_flank)

    merged_batch = output_dir / "load_sv_indel_cohort.batch"
    merged_lines = load_lines(
        reference, [merged_bam], sv_vcf, indel_vcf, args.color_by, group_merged=True
    )
    if first_locus:
        merged_lines.append(f"goto {first_locus}")
    merged_lines.append(f"saveSession {output_dir / 'sv_indel_cohort_session.xml'}")
    merged_batch.write_text("\n".join(merged_lines) + "\n", encoding="utf-8")

    individual_batch = output_dir / "load_sv_indel_individual_cells.batch"
    individual_lines = load_lines(
        reference, individual_bams, sv_vcf, indel_vcf, args.color_by, group_merged=False
    )
    if first_locus:
        individual_lines.append(f"goto {first_locus}")
    individual_lines.append(
        f"saveSession {output_dir / 'sv_indel_individual_cells_session.xml'}"
    )
    individual_batch.write_text("\n".join(individual_lines) + "\n", encoding="utf-8")

    sv_snapshot_batch = output_dir / "snapshot_sv_candidates.batch"
    sv_snapshot_lines = load_lines(
        reference, [merged_bam], sv_vcf, indel_vcf, args.color_by, group_merged=True
    )
    sv_snapshot_lines.extend([f"snapshotDirectory {snapshot_dir}", "setSleepInterval 150"])

    sv_loci_tsv = output_dir / "ranked_sv_loci.tsv"
    with sv_loci_tsv.open("w", encoding="utf-8") as handle:
        handle.write(
            "rank\tchrom\tpos\tid\tsvtype\tend\tsvlen\tqual\t"
            "mate_chrom\tmate_pos\tprimary_locus\tmate_locus\n"
        )
        for rank, sv in enumerate(svs, start=1):
            locus = primary_sv_locus(sv, args.sv_flank, args.max_span_view)
            mate_locus = ""
            if sv.mate_chrom and sv.mate_pos:
                mate_locus = region(sv.mate_chrom, sv.mate_pos, args.sv_flank)
            handle.write(
                f"{rank}\t{sv.chrom}\t{sv.pos}\t{sv.identifier}\t{sv.svtype}\t"
                f"{sv.end if sv.end is not None else '.'}\t"
                f"{sv.svlen if sv.svlen is not None else '.'}\t{sv.qual:g}\t"
                f"{sv.mate_chrom or '.'}\t{sv.mate_pos or '.'}\t{locus}\t{mate_locus}\n"
            )
            safe_chrom = sv.chrom.replace("/", "_")
            sv_snapshot_lines.extend(
                [
                    f"goto {locus}",
                    f"snapshot {rank:04d}_{sv.svtype}_{safe_chrom}_{sv.pos}_primary.png",
                ]
            )
            if mate_locus and (sv.mate_chrom != sv.chrom or sv.mate_pos != sv.end):
                safe_mate = (sv.mate_chrom or "mate").replace("/", "_")
                sv_snapshot_lines.extend(
                    [
                        f"goto {mate_locus}",
                        f"snapshot {rank:04d}_{sv.svtype}_{safe_mate}_{sv.mate_pos}_mate.png",
                    ]
                )
    sv_snapshot_batch.write_text("\n".join(sv_snapshot_lines) + "\n", encoding="utf-8")

    indel_snapshot_batch = output_dir / "snapshot_indel_candidates.batch"
    indel_snapshot_lines = load_lines(
        reference, [merged_bam], sv_vcf, indel_vcf, args.color_by, group_merged=True
    )
    indel_snapshot_lines.extend(
        [f"snapshotDirectory {snapshot_dir}", "setSleepInterval 150"]
    )

    indel_loci_tsv = output_dir / "ranked_indel_loci.tsv"
    with indel_loci_tsv.open("w", encoding="utf-8") as handle:
        handle.write("rank\tchrom\tpos\tid\ttype\tsize\tref\talt\tqual\tlocus\n")
        for rank, indel in enumerate(indels, start=1):
            locus = region(indel.chrom, indel.pos, args.indel_flank)
            handle.write(
                f"{rank}\t{indel.chrom}\t{indel.pos}\t{indel.identifier}\t"
                f"{indel.indel_type}\t{indel.size}\t{indel.ref}\t{indel.alt}\t"
                f"{indel.qual:g}\t{locus}\n"
            )
            safe_chrom = indel.chrom.replace("/", "_")
            indel_snapshot_lines.extend(
                [
                    f"goto {locus}",
                    f"sort BASE {indel.chrom}:{indel.pos}",
                    f"snapshot {rank:04d}_{indel.indel_type}_{safe_chrom}_{indel.pos}.png",
                ]
            )
    indel_snapshot_batch.write_text(
        "\n".join(indel_snapshot_lines) + "\n", encoding="utf-8"
    )

    print(f"Structural variants selected for IGV: {len(svs)}")
    print(f"Short indels selected for IGV: {len(indels)}")
    print(f"Wrote: {merged_batch}")
    print(f"Wrote: {individual_batch}")
    print(f"Wrote: {sv_snapshot_batch}")
    print(f"Wrote: {indel_snapshot_batch}")
    print(f"Wrote: {sv_loci_tsv}")
    print(f"Wrote: {indel_loci_tsv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
