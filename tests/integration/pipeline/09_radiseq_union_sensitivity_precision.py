#!/usr/bin/env python3
"""
Unionized RadiSeq truth-vs-VCF evaluator.

Purpose
-------
Combine short-indel and structural-variant evaluation in one script while
preserving the RadiSeq truth conventions used by the existing comparator
scripts.

The script evaluates:
  * short insertions/deletions from 1..--indel-max bp (default 1..100 bp),
  * long deletions,
  * balanced inversions,
  * balanced translocations,
  * deletion-insertion (Del-Ins) events,
  * each caller separately, and
  * the union of all supplied callers.

Metrics
-------
Sensitivity is truth-event based:
    TP truth events / all truth events in the category.

Precision is prediction-cluster based:
    prediction clusters touching >=1 compatible truth event /
    all prediction clusters in the category.

Prediction clustering deduplicates near-identical records (including opposite
BND mate records and cross-caller duplicates) before precision is calculated.
This prevents a paired BND representation from automatically counting as two
independent predictions.

Important limitation: VCF-site evaluation is not genotype/sample-aware.  If a
multi-sample cohort VCF is supplied, the script evaluates variant sites across
the cohort, matching the behavior of the prior RadiSeq comparator scripts.

Input VCFs may be plain .vcf or .vcf.gz. Binary .bcf is intentionally rejected.
No third-party Python packages are required.

Example
-------
python3 radiseq_union_sensitivity_precision.py \
    --truth mutations.txt \
    --vcf BWA_2read=cohort.bwamem.indels.2read.vcf.gz \
    --vcf Bowtie2_2read=cohort.bowtie2.indels.2read.vcf.gz \
    --vcf Delly=cohort.delly.raw.vcf.gz \
    --vcf Manta=cohort.manta.candidateSV.vcf.gz \
    --outdir union_metrics
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path


TRUTH_TYPES = {
    "short_insertion",
    "short_deletion",
    "long_deletion",
    "balanced_inversion",
    "balanced_translocation",
    "deletion_insertion",
}

SHORT_TYPES = {"short_insertion", "short_deletion"}
STRUCTURAL_TYPES = {
    "long_deletion",
    "balanced_inversion",
    "balanced_translocation",
    "deletion_insertion",
}

# These are considered relevant SV predictions when calculating precision.
# INS/DEL records are classified as short indels when their called size is
# <= indel_max, otherwise they are classified as SV predictions.
SV_PREDICTION_TYPES = {"DEL", "DUP", "INV", "INS", "BND", "TRA"}


# ---------------------------------------------------------------------------
# Basic parsing / coordinate helpers
# ---------------------------------------------------------------------------

def canonical_chrom(name: str) -> str:
    """Convert RadiSeq/GRCh38 chromosome names to 1..22/X/Y when possible."""
    name = str(name).strip()

    m = re.fullmatch(r"chr(\d+)a_copy[12]", name)
    if m:
        return str(int(m.group(1)))

    # Current RadiSeq diploid reference convention used by the supplied scripts.
    if name == "chrXY_2a":
        return "X"
    if name == "chrXY_1a":
        return "Y"

    m = re.fullmatch(r"chr(?:omosome)?([0-9]+|X|Y)", name, re.IGNORECASE)
    if m:
        x = m.group(1).upper()
        return str(int(x)) if x.isdigit() else x

    # GRCh38 primary accessions NC_000001.* ... NC_000024.*
    m = re.fullmatch(r"NC_0*(\d+)\.\d+", name)
    if m:
        n = int(m.group(1))
        if n == 23:
            return "X"
        if n == 24:
            return "Y"
        return str(n)

    return name


def parse_info(info_text: str) -> dict[str, object]:
    info: dict[str, object] = {}
    for token in info_text.split(";"):
        if "=" in token:
            key, value = token.split("=", 1)
            info[key] = value
        elif token:
            info[token] = True
    return info


def first_int(value, default=None):
    if value is None:
        return default
    try:
        return int(str(value).split(",")[0])
    except (TypeError, ValueError):
        return default


def safe_float(value, default=None):
    if value in (None, ".", ""):
        return default
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def open_text(path: Path):
    if path.suffix.lower() == ".bcf":
        raise ValueError(
            f"{path} is BCF. Convert it first, for example: "
            f"bcftools view -Oz -o calls.vcf.gz {path}"
        )
    return gzip.open(path, "rt", errors="replace") if str(path).endswith(".gz") else path.open(errors="replace")


# ---------------------------------------------------------------------------
# Truth loading and event construction
# ---------------------------------------------------------------------------

def load_truth(path: Path) -> list[dict]:
    """Read the RadiSeq tab-delimited truth report."""
    rows: list[dict] = []

    with path.open(errors="replace") as fh:
        header = None
        for line in fh:
            if line.startswith("cell_id\t"):
                header = line.rstrip("\n").split("\t")
                break

        if header is None:
            raise ValueError(f"Could not find truth-table header in {path}")

        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            values = line.rstrip("\n").split("\t")
            if len(values) != len(header):
                continue
            row = dict(zip(header, values))
            if row.get("mutation_type") in TRUTH_TYPES:
                rows.append(row)

    return rows


def build_length_edits(truth_rows: list[dict]) -> dict[tuple[str, str], list[tuple[int, int]]]:
    """
    Build original-reference length edits for translocation coordinate repair.

    RadiSeq translocation cut sites are recorded after local mutations.  These
    edits map those post-local coordinates back to the original reference used
    by the VCF callers.
    """
    edits: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)

    for row in truth_rows:
        mutation_type = row["mutation_type"]
        subtype = row.get("subtype", "")
        length = int(row["length_bp"])
        delta = 0

        if mutation_type == "short_insertion":
            delta = length
        elif mutation_type == "short_deletion":
            delta = -length
        elif mutation_type == "long_deletion":
            delta = -length
        elif mutation_type == "deletion_insertion":
            if subtype == "in":
                delta = length
            elif subtype == "del":
                delta = -length

        if delta:
            edits[(row["cell_id"], row["contig"])].append((int(row["start_0based"]), delta))

    for contig in edits:
        edits[contig].sort()

    return edits


def postlocal_to_reference(contig: tuple[str, str], mutated_position: int,
                           edits: dict[tuple[str, str], list[tuple[int, int]]]) -> int:
    """Convert a post-local-mutation cut site to original-reference position."""
    cumulative_delta = 0
    for original_start, delta in edits.get(contig, []):
        mutated_start = original_start + cumulative_delta
        if mutated_position < mutated_start:
            break
        cumulative_delta += delta
    return mutated_position - cumulative_delta


def build_truth_events(truth_rows: list[dict]) -> list[dict]:
    """
    Collapse paired truth rows into biological events.

    balanced_translocation and deletion_insertion rows sharing event_id are
    collapsed. Other truth rows remain individual events.
    """
    events: list[dict] = []
    paired: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    serial = 0

    for row in truth_rows:
        mutation_type = row["mutation_type"]
        event_id = row.get("event_id", ".")
        cell_id = row.get("cell_id", "")

        if mutation_type in {"balanced_translocation", "deletion_insertion"} and event_id != ".":
            # RadiSeq event_id values are local to each cell and can repeat.
            paired[(cell_id, mutation_type, event_id)].append(row)
        else:
            serial += 1
            events.append({
                "uid": f"{mutation_type}:{serial}",
                "type": mutation_type,
                "event_id": event_id,
                "rows": [row],
            })

    for (cell_id, mutation_type, event_id), rows in paired.items():
        events.append({
            "uid": f"{cell_id}:{mutation_type}:{event_id}",
            "type": mutation_type,
            "event_id": event_id,
            "cell_id": cell_id,
            "rows": rows,
        })

    return events


def truth_event_length(event: dict) -> int | None:
    if not event.get("rows"):
        return None
    mutation_type = event["type"]
    rows = event["rows"]

    if mutation_type in {"short_insertion", "short_deletion", "long_deletion", "balanced_inversion"}:
        return int(rows[0]["length_bp"])

    if mutation_type == "deletion_insertion":
        dele = [r for r in rows if r.get("subtype") == "del"]
        if dele:
            return int(dele[0]["length_bp"])
        return int(rows[0]["length_bp"])

    return None


def truth_category(event: dict, indel_max: int) -> str | None:
    if event["type"] in SHORT_TYPES:
        length = truth_event_length(event)
        if length is not None and 1 <= length <= indel_max:
            return "indel"
        return None
    if event["type"] in STRUCTURAL_TYPES:
        return "sv"
    return None


# ---------------------------------------------------------------------------
# VCF loading and prediction classification
# ---------------------------------------------------------------------------

def load_vcf(path: Path, caller: str, pass_only: bool = False) -> list[dict]:
    """
    Load enough VCF information for matching.

    Coordinates are normalized to the RadiSeq comparison convention:
      * VCF POS is converted from 1-based to 0-based.
      * INFO/END (1-based inclusive) is numerically equal to a 0-based
        half-open interval end and is therefore retained numerically.
      * BND remote positions are converted from 1-based to 0-based.

    Sequence-resolved deletions without INFO/END have an approximate end
    reconstructed from SVLEN/REF/ALT. The matching tolerance absorbs the
    conventional VCF anchor-base offset.
    """
    calls: list[dict] = []

    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue

            chrom, pos_text, record_id, ref, alt, qual, filt, info_text = fields[:8]
            if pass_only and filt != "PASS":
                continue

            info = parse_info(info_text)
            pos = int(pos_text) - 1

            svtype = str(info.get("SVTYPE", "")).upper()
            if not svtype:
                if len(alt) > len(ref):
                    svtype = "INS"
                elif len(ref) > len(alt):
                    svtype = "DEL"
                else:
                    svtype = "OTHER"

            symbolic_alt = (
                alt.startswith("<")
                or "[" in alt
                or "]" in alt
                or alt == "*"
            )

            svlen = first_int(info.get("SVLEN"))
            if svlen is None and svtype in {"INS", "DEL"} and not symbolic_alt:
                svlen = len(alt) - len(ref)

            info_end = first_int(info.get("END"))
            if info_end is not None:
                end = info_end
            elif svtype == "DEL" and svlen is not None:
                # Approximate half-open end; short-indel matching tolerates the
                # standard VCF anchor-base offset.
                end = pos + abs(svlen)
            else:
                end = pos

            if svlen is None and svtype == "DEL" and info_end is not None:
                svlen = -(abs(end - pos))
            elif svlen is None and svtype == "DUP" and info_end is not None:
                svlen = abs(end - pos)

            remote_chrom = None
            remote_pos = None
            if svtype in {"BND", "TRA"}:
                if "CHR2" in info:
                    remote_chrom = canonical_chrom(str(info["CHR2"]))
                    remote_1 = first_int(info.get("POS2"))
                    if remote_1 is None:
                        remote_1 = first_int(info.get("END"))
                    if remote_1 is not None:
                        remote_pos = remote_1 - 1
                else:
                    match = re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]", alt)
                    if match:
                        remote_chrom = canonical_chrom(match.group(1))
                        remote_pos = int(match.group(2)) - 1

            idx = len(calls)
            calls.append({
                "uid": f"{caller}:{idx}",
                "caller": caller,
                "index": idx,
                "chrom": canonical_chrom(chrom),
                "raw_chrom": chrom,
                "pos": pos,
                "end": end,
                "id": record_id,
                "ref": ref,
                "alt": alt,
                "qual": safe_float(qual),
                "filter": filt,
                "type": svtype,
                "svlen": svlen,
                "remote_chrom": remote_chrom,
                "remote_pos": remote_pos,
                "mateid": str(info.get("MATEID", "")),
                "event": str(info.get("EVENT", "")),
                "source_path": str(path),
            })

    return calls


def call_length(call: dict) -> int | None:
    if call.get("svlen") is not None:
        return abs(int(call["svlen"]))
    if call["type"] in {"DEL", "DUP", "INV"} and call.get("end") is not None:
        d = abs(int(call["end"]) - int(call["pos"]))
        return d if d > 0 else None
    return None


def prediction_category(call: dict, indel_max: int) -> str | None:
    t = call["type"]
    length = call_length(call)

    if t in {"INS", "DEL"} and length is not None and 1 <= length <= indel_max:
        return "indel"

    if t in SV_PREDICTION_TYPES:
        return "sv"

    return None


# ---------------------------------------------------------------------------
# Truth-to-prediction matching
# ---------------------------------------------------------------------------

def bnd_matches_pair(call: dict, chrom1: str, pos1: int,
                     chrom2: str, pos2: int, tolerance: int):
    """Match a BND/TRA regardless of which endpoint is written first."""
    if call["type"] not in {"BND", "TRA"} or call.get("remote_chrom") is None or call.get("remote_pos") is None:
        return False, None

    if (
        call["chrom"] == chrom1
        and call["remote_chrom"] == chrom2
        and abs(call["pos"] - pos1) <= tolerance
        and abs(call["remote_pos"] - pos2) <= tolerance
    ):
        return True, max(abs(call["pos"] - pos1), abs(call["remote_pos"] - pos2))

    if (
        call["chrom"] == chrom2
        and call["remote_chrom"] == chrom1
        and abs(call["pos"] - pos2) <= tolerance
        and abs(call["remote_pos"] - pos1) <= tolerance
    ):
        return True, max(abs(call["pos"] - pos2), abs(call["remote_pos"] - pos1))

    return False, None


def find_event_matches(event: dict, calls: list[dict], edits: dict,
                       short_tol: int, sv_tol: int,
                       length_fraction: float) -> tuple[bool, set[int], int | None, str]:
    """
    Return (event_detected, matching_call_indices, best_distance, note).

    matching_call_indices may contain partial evidence for composite Del-Ins
    events even when event_detected is False. This is intentional: such a
    breakpoint is still a true-positive prediction for precision, while full
    event sensitivity requires the complete event representation.
    """
    mutation_type = event["type"]
    rows = event["rows"]
    matching: set[int] = set()
    distances: list[int] = []

    if mutation_type in {"short_insertion", "short_deletion", "long_deletion"}:
        row = rows[0]
        chrom = canonical_chrom(row["contig"])
        truth_start = int(row["start_0based"])
        truth_end = int(row["end_0based_exclusive"])
        truth_length = int(row["length_bp"])

        target_type = "INS" if mutation_type == "short_insertion" else "DEL"
        tolerance = short_tol if mutation_type.startswith("short_") else sv_tol
        allowed_length_error = max(2, math.ceil(length_fraction * truth_length))

        for i, call in enumerate(calls):
            if call["type"] != target_type or call["chrom"] != chrom:
                continue

            start_distance = abs(call["pos"] - truth_start)
            end_distance = abs(call["end"] - truth_end) if target_type == "DEL" else start_distance
            called_length = call_length(call)

            # Long deletion SV calls can be imprecise. If both breakpoints are
            # within sv_tol, do not add a separate restrictive length test.
            if mutation_type == "long_deletion":
                length_ok = True
            else:
                length_ok = (
                    called_length is None
                    or abs(called_length - truth_length) <= allowed_length_error
                )

            if (
                start_distance <= tolerance
                and (target_type == "INS" or end_distance <= tolerance)
                and length_ok
            ):
                matching.add(i)
                distances.append(max(start_distance, end_distance))

        return bool(matching), matching, min(distances) if distances else None, ""

    if mutation_type == "balanced_inversion":
        row = rows[0]
        chrom = canonical_chrom(row["contig"])
        truth_start = int(row["start_0based"])
        truth_end = int(row["end_0based_exclusive"])

        for i, call in enumerate(calls):
            if call["chrom"] != chrom:
                continue

            if call["type"] == "INV":
                if abs(call["pos"] - truth_start) <= sv_tol and abs(call["end"] - truth_end) <= sv_tol:
                    matching.add(i)
                    distances.append(max(abs(call["pos"] - truth_start), abs(call["end"] - truth_end)))

            elif call["type"] in {"BND", "TRA"} and call.get("remote_chrom") == chrom:
                ok, distance = bnd_matches_pair(call, chrom, truth_start, chrom, truth_end, sv_tol)
                if ok:
                    matching.add(i)
                    distances.append(distance)

        note = "Accepts explicit INV or intra-chromosomal BND/TRA breakpoint representation."
        return bool(matching), matching, min(distances) if distances else None, note

    if mutation_type == "balanced_translocation":
        if len(rows) < 2:
            return False, set(), None, "Incomplete paired truth event."

        row1, row2 = rows[:2]
        chrom1 = canonical_chrom(row1["contig"])
        chrom2 = canonical_chrom(row2["contig"])
        pos1 = postlocal_to_reference((row1["cell_id"], row1["contig"]), int(row1["start_0based"]), edits)
        pos2 = postlocal_to_reference((row2["cell_id"], row2["contig"]), int(row2["start_0based"]), edits)

        for i, call in enumerate(calls):
            ok, distance = bnd_matches_pair(call, chrom1, pos1, chrom2, pos2, sv_tol)
            if ok:
                matching.add(i)
                distances.append(distance)

        note = "Truth translocation cut sites converted from post-local to original-reference coordinates."
        return bool(matching), matching, min(distances) if distances else None, note

    if mutation_type == "deletion_insertion":
        insertion_rows = [r for r in rows if r.get("subtype") == "in"]
        deletion_rows = [r for r in rows if r.get("subtype") == "del"]
        if not insertion_rows or not deletion_rows:
            return False, set(), None, "Incomplete deletion-insertion truth event."

        recipient = insertion_rows[0]
        donor = deletion_rows[0]

        recipient_chrom = canonical_chrom(recipient["contig"])
        recipient_pos = int(recipient["start_0based"])
        donor_chrom = canonical_chrom(donor["contig"])
        donor_start = int(donor["start_0based"])
        donor_end = int(donor["end_0based_exclusive"])
        truth_length = int(donor["length_bp"])
        allowed_length_error = max(2, math.ceil(length_fraction * truth_length))

        side_matches = [set(), set()]
        side_distances = [[], []]
        donor_del_matches: set[int] = set()
        recipient_ins_matches: set[int] = set()
        decomposed_distances: list[int] = []

        for i, call in enumerate(calls):
            # Representation A: two junctions linking recipient to each donor boundary.
            for side, donor_pos in enumerate((donor_start, donor_end)):
                ok, distance = bnd_matches_pair(
                    call,
                    recipient_chrom,
                    recipient_pos,
                    donor_chrom,
                    donor_pos,
                    sv_tol,
                )
                if ok:
                    side_matches[side].add(i)
                    side_distances[side].append(distance)

            # Representation B: decomposed donor DEL + recipient INS.
            if call["type"] == "DEL" and call["chrom"] == donor_chrom:
                if abs(call["pos"] - donor_start) <= sv_tol and abs(call["end"] - donor_end) <= sv_tol:
                    donor_del_matches.add(i)
                    decomposed_distances.append(max(abs(call["pos"] - donor_start), abs(call["end"] - donor_end)))

            if call["type"] == "INS" and call["chrom"] == recipient_chrom:
                called_length = call_length(call)
                length_ok = called_length is None or abs(called_length - truth_length) <= allowed_length_error
                if abs(call["pos"] - recipient_pos) <= sv_tol and length_ok:
                    recipient_ins_matches.add(i)
                    decomposed_distances.append(abs(call["pos"] - recipient_pos))

        bnd_detected = bool(side_matches[0]) and bool(side_matches[1])
        decomposed_detected = bool(donor_del_matches) and bool(recipient_ins_matches)

        matching = side_matches[0] | side_matches[1] | donor_del_matches | recipient_ins_matches
        all_distances = side_distances[0] + side_distances[1] + decomposed_distances
        note = (
            "Complete Del-Ins detection accepts either both recipient-to-donor BND/TRA junctions "
            "or a donor DEL plus recipient INS representation."
        )
        return (
            bnd_detected or decomposed_detected,
            matching,
            min(all_distances) if all_distances else None,
            note,
        )

    return False, set(), None, "Unsupported truth mutation type."


# ---------------------------------------------------------------------------
# Prediction clustering for precision
# ---------------------------------------------------------------------------

def canonical_bnd_endpoints(call: dict):
    if call.get("remote_chrom") is None or call.get("remote_pos") is None:
        return None
    a = (call["chrom"], int(call["pos"]))
    b = (call["remote_chrom"], int(call["remote_pos"]))
    return tuple(sorted((a, b)))


def lengths_compatible(a: int | None, b: int | None, length_fraction: float) -> bool:
    if a is None or b is None:
        return True
    allowed = max(2, math.ceil(length_fraction * max(a, b)))
    return abs(a - b) <= allowed


def calls_equivalent(a: dict, b: dict, short_tol: int, sv_tol: int,
                     length_fraction: float, indel_max: int) -> bool:
    """Approximate equality used to union duplicate predictions."""
    cat_a = prediction_category(a, indel_max)
    cat_b = prediction_category(b, indel_max)
    if cat_a is None or cat_a != cat_b:
        return False

    type_a = "BND" if a["type"] in {"BND", "TRA"} else a["type"]
    type_b = "BND" if b["type"] in {"BND", "TRA"} else b["type"]
    if type_a != type_b:
        return False

    tolerance = short_tol if cat_a == "indel" else sv_tol

    if type_a == "BND":
        ea = canonical_bnd_endpoints(a)
        eb = canonical_bnd_endpoints(b)
        if ea is not None and eb is not None:
            return (
                ea[0][0] == eb[0][0]
                and ea[1][0] == eb[1][0]
                and abs(ea[0][1] - eb[0][1]) <= tolerance
                and abs(ea[1][1] - eb[1][1]) <= tolerance
            )
        # If one/both remote endpoints are unavailable, only deduplicate very
        # similar local breakends of the same type/chromosome.
        return a["chrom"] == b["chrom"] and abs(a["pos"] - b["pos"]) <= tolerance

    if a["chrom"] != b["chrom"]:
        return False

    if type_a == "INS":
        return (
            abs(a["pos"] - b["pos"]) <= tolerance
            and lengths_compatible(call_length(a), call_length(b), length_fraction)
        )

    if type_a in {"DEL", "INV", "DUP"}:
        return (
            abs(a["pos"] - b["pos"]) <= tolerance
            and abs(a["end"] - b["end"]) <= tolerance
            and lengths_compatible(call_length(a), call_length(b), length_fraction)
        )

    return False


def cluster_calls(calls: list[dict], short_tol: int, sv_tol: int,
                  length_fraction: float, indel_max: int) -> list[dict]:
    """Greedily cluster near-identical relevant predictions."""
    relevant = [c for c in calls if prediction_category(c, indel_max) is not None]
    relevant.sort(key=lambda c: (
        prediction_category(c, indel_max) or "",
        c["type"], c["chrom"], c["pos"], c.get("remote_chrom") or "", c.get("remote_pos") or -1,
        c["caller"], c["index"],
    ))

    clusters: list[dict] = []
    for call in relevant:
        placed = False
        for cluster in clusters:
            if calls_equivalent(cluster["representative"], call, short_tol, sv_tol, length_fraction, indel_max):
                cluster["members"].append(call)
                placed = True
                break
        if not placed:
            clusters.append({"representative": call, "members": [call]})

    for i, cluster in enumerate(clusters, start=1):
        cluster["cluster_id"] = f"P{i:06d}"
        rep = cluster["representative"]
        cluster["category"] = prediction_category(rep, indel_max)
        cluster["call_type"] = "BND" if rep["type"] in {"BND", "TRA"} else rep["type"]
        lengths = [call_length(c) for c in cluster["members"] if call_length(c) is not None]
        cluster["called_length"] = int(round(statistics.median(lengths))) if lengths else None

    return clusters


# ---------------------------------------------------------------------------
# Reporting helpers
# ---------------------------------------------------------------------------

def ratio(num: int, den: int) -> str:
    return f"{num / den:.6f}" if den else ""


def f1_score(sensitivity: str, precision: str) -> str:
    if sensitivity == "" or precision == "":
        return ""
    s = float(sensitivity)
    p = float(precision)
    return f"{2 * s * p / (s + p):.6f}" if (s + p) else "0.000000"


def event_description(event: dict, edits: dict) -> tuple[str, str]:
    rows = event["rows"]
    mutation_type = event["type"]

    if mutation_type == "balanced_translocation" and len(rows) >= 2:
        parts = []
        for row in rows[:2]:
            corrected = postlocal_to_reference((row["cell_id"], row["contig"]), int(row["start_0based"]), edits)
            parts.append(f"{canonical_chrom(row['contig'])}:{corrected}")
        return "|".join(row["contig"] for row in rows[:2]), "<->".join(parts)

    if mutation_type == "deletion_insertion":
        ins = [r for r in rows if r.get("subtype") == "in"]
        dele = [r for r in rows if r.get("subtype") == "del"]
        if ins and dele:
            ir, dr = ins[0], dele[0]
            return (
                f"{ir['contig']}|{dr['contig']}",
                f"recipient {canonical_chrom(ir['contig'])}:{ir['start_0based']}; "
                f"donor {canonical_chrom(dr['contig'])}:{dr['start_0based']}-{dr['end_0based_exclusive']}",
            )

    row = rows[0]
    return (
        row["contig"],
        f"{canonical_chrom(row['contig'])}:{row['start_0based']}-{row['end_0based_exclusive']}",
    )


def make_indel_bins(indel_max: int, width: int) -> list[tuple[int, int]]:
    bins = []
    low = 1
    while low <= indel_max:
        high = min(indel_max, low + width - 1)
        bins.append((low, high))
        low = high + 1
    return bins


def source_metrics(
    source: str,
    target_events: list[dict],
    event_detected: dict[str, bool],
    clusters: list[dict],
    cluster_truths: dict[str, set[str]],
) -> list[dict]:
    rows = []
    for category, event_selector, cluster_selector in (
        ("indels_1_to_max", lambda e: e["eval_category"] == "indel", lambda c: c["category"] == "indel"),
        ("structural_variants", lambda e: e["eval_category"] == "sv", lambda c: c["category"] == "sv"),
        ("all_target_variants", lambda e: True, lambda c: True),
    ):
        ev = [e for e in target_events if event_selector(e)]
        pred = [c for c in clusters if cluster_selector(c)]
        detected = sum(bool(event_detected.get(e["uid"], False)) for e in ev)
        tp_pred = sum(bool(cluster_truths.get(c["cluster_id"], set())) for c in pred)
        sensitivity = ratio(detected, len(ev))
        precision = ratio(tp_pred, len(pred))
        rows.append({
            "source": source,
            "category": category,
            "truth_events": len(ev),
            "detected_truth_events": detected,
            "false_negative_truth_events": len(ev) - detected,
            "sensitivity": sensitivity,
            "prediction_clusters": len(pred),
            "true_positive_prediction_clusters": tp_pred,
            "false_positive_prediction_clusters": len(pred) - tp_pred,
            "precision": precision,
            "f1": f1_score(sensitivity, precision),
        })
    return rows


def indel_bin_metrics(
    source: str,
    target_events: list[dict],
    event_detected: dict[str, bool],
    clusters: list[dict],
    cluster_truths: dict[str, set[str]],
    bins: list[tuple[int, int]],
) -> list[dict]:
    rows = []

    for low, high in bins:
        for label, truth_types, call_types in (
            ("insertions", {"short_insertion"}, {"INS"}),
            ("deletions", {"short_deletion"}, {"DEL"}),
            ("combined", SHORT_TYPES, {"INS", "DEL"}),
        ):
            ev = [
                e for e in target_events
                if e["type"] in truth_types
                and e["length_bp"] is not None
                and low <= e["length_bp"] <= high
            ]
            pred = [
                c for c in clusters
                if c["category"] == "indel"
                and c["call_type"] in call_types
                and c["called_length"] is not None
                and low <= c["called_length"] <= high
            ]

            detected = sum(bool(event_detected.get(e["uid"], False)) for e in ev)
            tp_pred = sum(bool(cluster_truths.get(c["cluster_id"], set())) for c in pred)
            sensitivity = ratio(detected, len(ev))
            precision = ratio(tp_pred, len(pred))

            rows.append({
                "source": source,
                "indel_type": label,
                "size_bin": f"{low}-{high} bp",
                "min_bp": low,
                "max_bp": high,
                "truth_events": len(ev),
                "detected_truth_events": detected,
                "missed_truth_events": len(ev) - detected,
                "sensitivity": sensitivity,
                "prediction_clusters": len(pred),
                "true_positive_prediction_clusters": tp_pred,
                "false_positive_prediction_clusters": len(pred) - tp_pred,
                "precision": precision,
                "f1": f1_score(sensitivity, precision),
            })

    return rows


def sv_sensitivity_rows(source: str, target_events: list[dict], event_detected: dict[str, bool]) -> list[dict]:
    rows = []
    for mutation_type in [
        "long_deletion",
        "balanced_inversion",
        "balanced_translocation",
        "deletion_insertion",
    ]:
        ev = [e for e in target_events if e["type"] == mutation_type]
        detected = sum(bool(event_detected.get(e["uid"], False)) for e in ev)
        rows.append({
            "source": source,
            "mutation_type": mutation_type,
            "truth_events": len(ev),
            "detected_truth_events": detected,
            "missed_truth_events": len(ev) - detected,
            "sensitivity": ratio(detected, len(ev)),
        })
    return rows


def parse_vcf_argument(text: str) -> tuple[str, Path]:
    if "=" not in text:
        raise argparse.ArgumentTypeError("--vcf must be LABEL=path/to/file.vcf[.gz]")
    label, path = text.split("=", 1)
    label, path = label.strip(), path.strip()
    if not label or not path:
        raise argparse.ArgumentTypeError("--vcf must be LABEL=path/to/file.vcf[.gz]")
    return label, Path(path)


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]):
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Unionized RadiSeq evaluator for 1-100 bp indels and structural variants, "
            "with sensitivity and prediction-cluster precision."
        )
    )
    parser.add_argument("--truth", required=True, type=Path)
    parser.add_argument(
        "--vcf", action="append", required=True, type=parse_vcf_argument,
        metavar="LABEL=FILE", help="Repeat for BWA/Bowtie2/Delly/Manta/etc."
    )
    parser.add_argument("--outdir", type=Path, default=Path("union_sensitivity_precision"))
    parser.add_argument("--indel-max", type=int, default=100,
                        help="Maximum truth/call size considered a short indel (default: 100).")
    parser.add_argument("--indel-bin-width", type=int, default=10,
                        help="Width of indel bins in bp (default: 10).")
    parser.add_argument("--short-tol", type=int, default=10,
                        help="Short-indel breakpoint tolerance in bp (default: 10).")
    parser.add_argument("--sv-tol", type=int, default=100,
                        help="SV breakpoint tolerance in bp (default: 100).")
    parser.add_argument("--length-fraction", type=float, default=0.10,
                        help="Allowed fractional short-indel length error (default: 0.10).")
    parser.add_argument("--pass-only", action="store_true",
                        help="Only use VCF records with FILTER exactly PASS.")
    args = parser.parse_args()

    if args.indel_max < 1 or args.indel_bin_width < 1:
        parser.error("--indel-max and --indel-bin-width must be >=1")
    if args.short_tol < 0 or args.sv_tol < 0 or args.length_fraction < 0:
        parser.error("tolerances and --length-fraction must be non-negative")
    if not args.truth.is_file():
        parser.error(f"Truth file not found: {args.truth}")

    labels = [label for label, _ in args.vcf]
    if len(labels) != len(set(labels)):
        parser.error("Each --vcf LABEL must be unique.")
    for _, path in args.vcf:
        if not path.is_file():
            parser.error(f"VCF file not found: {path}")

    args.outdir.mkdir(parents=True, exist_ok=True)

    truth_rows = load_truth(args.truth)
    edits = build_length_edits(truth_rows)
    events = build_truth_events(truth_rows)

    target_events = []
    ignored_truth_events = []
    for event in events:
        category = truth_category(event, args.indel_max)
        enriched = dict(event)
        enriched["length_bp"] = truth_event_length(event)
        enriched["eval_category"] = category
        if category is None:
            ignored_truth_events.append(enriched)
        else:
            target_events.append(enriched)

    print(f"Loaded {len(truth_rows)} truth-table rows.")
    print(f"Collapsed to {len(events)} biological truth events.")
    print(f"Evaluation target: {len(target_events)} events "
          f"({sum(e['eval_category']=='indel' for e in target_events)} indels 1-{args.indel_max} bp; "
          f"{sum(e['eval_category']=='sv' for e in target_events)} SVs).")
    if ignored_truth_events:
        print(f"Ignored {len(ignored_truth_events)} out-of-target truth events.")

    # Load all callers.
    calls_by_caller: dict[str, list[dict]] = {}
    all_calls: list[dict] = []
    for caller, path in args.vcf:
        calls = load_vcf(path, caller, pass_only=args.pass_only)
        calls_by_caller[caller] = calls
        all_calls.extend(calls)
        relevant_n = sum(prediction_category(c, args.indel_max) is not None for c in calls)
        type_counts = Counter(c["type"] for c in calls)
        type_text = ", ".join(f"{k}={v}" for k, v in sorted(type_counts.items())) or "none"
        print(f"{caller}: {len(calls)} VCF records; {relevant_n} target-relevant; types: {type_text}")

    # Match truth events against each caller and build call->truth maps.
    event_detected_by_caller: dict[str, dict[str, bool]] = {c: {} for c in labels}
    event_match_indices_by_caller: dict[str, dict[str, set[int]]] = {c: {} for c in labels}
    event_best_distance_by_caller: dict[str, dict[str, int | None]] = {c: {} for c in labels}
    event_note_by_caller: dict[str, dict[str, str]] = {c: {} for c in labels}
    call_truths_by_caller: dict[str, dict[int, set[str]]] = {c: defaultdict(set) for c in labels}

    for caller in labels:
        calls = calls_by_caller[caller]
        for event in target_events:
            detected, indices, best_distance, note = find_event_matches(
                event, calls, edits,
                short_tol=args.short_tol,
                sv_tol=args.sv_tol,
                length_fraction=args.length_fraction,
            )
            uid = event["uid"]
            event_detected_by_caller[caller][uid] = detected
            event_match_indices_by_caller[caller][uid] = indices
            event_best_distance_by_caller[caller][uid] = best_distance
            event_note_by_caller[caller][uid] = note
            for idx in indices:
                call_truths_by_caller[caller][idx].add(uid)

    # Per-caller prediction clusters and precision mappings.
    clusters_by_source: dict[str, list[dict]] = {}
    cluster_truths_by_source: dict[str, dict[str, set[str]]] = {}

    for caller in labels:
        clusters = cluster_calls(
            calls_by_caller[caller], args.short_tol, args.sv_tol,
            args.length_fraction, args.indel_max,
        )
        truth_map: dict[str, set[str]] = {}
        for cluster in clusters:
            touched = set()
            for call in cluster["members"]:
                touched.update(call_truths_by_caller[caller].get(call["index"], set()))
            truth_map[cluster["cluster_id"]] = touched
        clusters_by_source[caller] = clusters
        cluster_truths_by_source[caller] = truth_map

    # Union truth sensitivity: an event is detected by at least one caller.
    union_event_detected = {
        event["uid"]: any(event_detected_by_caller[c].get(event["uid"], False) for c in labels)
        for event in target_events
    }

    # For union precision, cluster all caller predictions together and attach any
    # truth touched by any member record.
    union_clusters = cluster_calls(
        all_calls, args.short_tol, args.sv_tol,
        args.length_fraction, args.indel_max,
    )
    union_cluster_truths: dict[str, set[str]] = {}
    for cluster in union_clusters:
        touched = set()
        for call in cluster["members"]:
            touched.update(call_truths_by_caller[call["caller"]].get(call["index"], set()))
        union_cluster_truths[cluster["cluster_id"]] = touched

    clusters_by_source["UNION"] = union_clusters
    cluster_truths_by_source["UNION"] = union_cluster_truths

    # ------------------------------------------------------------------
    # Metrics outputs
    # ------------------------------------------------------------------
    overall_rows = []
    bin_rows = []
    sv_rows = []
    bins = make_indel_bins(args.indel_max, args.indel_bin_width)

    for source in labels + ["UNION"]:
        detected_map = union_event_detected if source == "UNION" else event_detected_by_caller[source]
        clusters = clusters_by_source[source]
        cluster_truths = cluster_truths_by_source[source]

        overall_rows.extend(source_metrics(source, target_events, detected_map, clusters, cluster_truths))
        bin_rows.extend(indel_bin_metrics(source, target_events, detected_map, clusters, cluster_truths, bins))
        sv_rows.extend(sv_sensitivity_rows(source, target_events, detected_map))

    # Truth event matrix.
    event_rows = []
    for event in target_events:
        contigs, location = event_description(event, edits)
        row = {
            "event_uid": event["uid"],
            "event_id": event["event_id"],
            "mutation_type": event["type"],
            "evaluation_category": event["eval_category"],
            "truth_length_bp": event["length_bp"] if event["length_bp"] is not None else "",
            "truth_contigs": contigs,
            "truth_reference_location": location,
        }
        matched_callers = []
        for caller in labels:
            det = int(event_detected_by_caller[caller].get(event["uid"], False))
            row[f"detected__{caller}"] = det
            if det:
                matched_callers.append(caller)
        row["detected__UNION"] = int(union_event_detected[event["uid"]])
        row["matched_callers"] = ";".join(matched_callers)
        event_rows.append(row)

    # Prediction cluster audit table for all sources + union.
    event_type_by_uid = {e["uid"]: e["type"] for e in target_events}
    cluster_rows = []
    unmatched_cluster_rows = []

    for source in labels + ["UNION"]:
        for cluster in clusters_by_source[source]:
            rep = cluster["representative"]
            matched_truths = cluster_truths_by_source[source].get(cluster["cluster_id"], set())
            callers_present = sorted({m["caller"] for m in cluster["members"]})
            ids = sorted({m["id"] for m in cluster["members"] if m["id"] not in {"", "."}})
            row = {
                "source": source,
                "cluster_id": cluster["cluster_id"],
                "evaluation_category": cluster["category"],
                "call_type": cluster["call_type"],
                "called_length_bp": cluster["called_length"] if cluster["called_length"] is not None else "",
                "chrom": rep["chrom"],
                "pos_0based": rep["pos"],
                "end_0based_halfopen": rep["end"],
                "remote_chrom": rep.get("remote_chrom") or "",
                "remote_pos_0based": rep.get("remote_pos") if rep.get("remote_pos") is not None else "",
                "member_records": len(cluster["members"]),
                "callers_present": ";".join(callers_present),
                "vcf_ids": ";".join(ids),
                "matched_truth_events": len(matched_truths),
                "matched_truth_uids": ";".join(sorted(matched_truths)),
                "matched_truth_types": ";".join(sorted({event_type_by_uid[u] for u in matched_truths})),
                "true_positive_prediction": int(bool(matched_truths)),
            }
            cluster_rows.append(row)
            if not matched_truths:
                unmatched_cluster_rows.append(row)

    # Per-caller detailed truth matches, useful for diagnosing why an event was missed.
    detailed_rows = []
    for event in target_events:
        contigs, location = event_description(event, edits)
        for caller in labels:
            indices = event_match_indices_by_caller[caller][event["uid"]]
            matching_ids = sorted({
                calls_by_caller[caller][i]["id"] for i in indices
                if calls_by_caller[caller][i]["id"] not in {"", "."}
            })
            detailed_rows.append({
                "caller": caller,
                "event_uid": event["uid"],
                "event_id": event["event_id"],
                "mutation_type": event["type"],
                "evaluation_category": event["eval_category"],
                "truth_length_bp": event["length_bp"] if event["length_bp"] is not None else "",
                "truth_contigs": contigs,
                "truth_reference_location": location,
                "detected": int(event_detected_by_caller[caller][event["uid"]]),
                "matching_vcf_records": len(indices),
                "best_breakpoint_distance_bp": (
                    event_best_distance_by_caller[caller][event["uid"]]
                    if event_best_distance_by_caller[caller][event["uid"]] is not None else ""
                ),
                "matching_vcf_ids": ";".join(matching_ids),
                "notes": event_note_by_caller[caller][event["uid"]],
            })

    overall_path = args.outdir / "overall_metrics.csv"
    bins_path = args.outdir / "indel_bins_10bp.csv"
    sv_path = args.outdir / "sv_sensitivity.csv"
    event_path = args.outdir / "truth_event_detection_matrix.csv"
    detail_path = args.outdir / "truth_matches_by_caller.csv"
    clusters_path = args.outdir / "prediction_clusters.csv"
    unmatched_path = args.outdir / "unmatched_prediction_clusters.csv"

    write_csv(overall_path, overall_rows, [
        "source", "category", "truth_events", "detected_truth_events",
        "false_negative_truth_events", "sensitivity", "prediction_clusters",
        "true_positive_prediction_clusters", "false_positive_prediction_clusters",
        "precision", "f1",
    ])

    write_csv(bins_path, bin_rows, [
        "source", "indel_type", "size_bin", "min_bp", "max_bp",
        "truth_events", "detected_truth_events", "missed_truth_events", "sensitivity",
        "prediction_clusters", "true_positive_prediction_clusters",
        "false_positive_prediction_clusters", "precision", "f1",
    ])

    write_csv(sv_path, sv_rows, [
        "source", "mutation_type", "truth_events", "detected_truth_events",
        "missed_truth_events", "sensitivity",
    ])

    event_fields = [
        "event_uid", "event_id", "mutation_type", "evaluation_category",
        "truth_length_bp", "truth_contigs", "truth_reference_location",
    ] + [f"detected__{c}" for c in labels] + ["detected__UNION", "matched_callers"]
    write_csv(event_path, event_rows, event_fields)

    write_csv(detail_path, detailed_rows, [
        "caller", "event_uid", "event_id", "mutation_type", "evaluation_category",
        "truth_length_bp", "truth_contigs", "truth_reference_location", "detected",
        "matching_vcf_records", "best_breakpoint_distance_bp", "matching_vcf_ids", "notes",
    ])

    cluster_fields = [
        "source", "cluster_id", "evaluation_category", "call_type", "called_length_bp",
        "chrom", "pos_0based", "end_0based_halfopen", "remote_chrom",
        "remote_pos_0based", "member_records", "callers_present", "vcf_ids",
        "matched_truth_events", "matched_truth_uids", "matched_truth_types",
        "true_positive_prediction",
    ]
    write_csv(clusters_path, cluster_rows, cluster_fields)
    write_csv(unmatched_path, unmatched_cluster_rows, cluster_fields)

    # Run settings make the metrics reproducible in the thesis/results workflow.
    settings_path = args.outdir / "run_settings.txt"
    with settings_path.open("w") as fh:
        fh.write(f"truth={args.truth}\n")
        for caller, path in args.vcf:
            fh.write(f"vcf.{caller}={path}\n")
        fh.write(f"indel_max={args.indel_max}\n")
        fh.write(f"indel_bin_width={args.indel_bin_width}\n")
        fh.write(f"short_tol={args.short_tol}\n")
        fh.write(f"sv_tol={args.sv_tol}\n")
        fh.write(f"length_fraction={args.length_fraction}\n")
        fh.write(f"pass_only={int(args.pass_only)}\n")
        fh.write("precision_unit=prediction_cluster\n")
        fh.write("sensitivity_unit=truth_event\n")

    # Console summary.
    print("\nOverall metrics")
    for row in overall_rows:
        if row["category"] not in {"indels_1_to_max", "structural_variants", "all_target_variants"}:
            continue
        s = f"{float(row['sensitivity']):.1%}" if row["sensitivity"] else "n/a"
        p = f"{float(row['precision']):.1%}" if row["precision"] else "n/a"
        print(
            f"  {row['source']:<16} {row['category']:<22} "
            f"sens {row['detected_truth_events']}/{row['truth_events']} ({s}); "
            f"prec {row['true_positive_prediction_clusters']}/{row['prediction_clusters']} ({p})"
        )

    print("\nUnion short-indel sensitivity/precision by size")
    for row in bin_rows:
        if row["source"] != "UNION" or row["indel_type"] != "combined":
            continue
        s = f"{float(row['sensitivity']):.1%}" if row["sensitivity"] else "n/a"
        p = f"{float(row['precision']):.1%}" if row["precision"] else "n/a"
        print(
            f"  {row['size_bin']:>9}: sens {row['detected_truth_events']}/{row['truth_events']} ({s}); "
            f"prec {row['true_positive_prediction_clusters']}/{row['prediction_clusters']} ({p})"
        )

    print("\nWrote:")
    for path in [overall_path, bins_path, sv_path, event_path, detail_path, clusters_path, unmatched_path, settings_path]:
        print(f"  {path}")


if __name__ == "__main__":
    main()
