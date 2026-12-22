#!/usr/bin/env python3
"""RadiSeq scientific diagnostics; streaming FASTQ and alignment statistics."""

import collections as C
import csv
import gzip
import hashlib
import itertools
import json
import math
import re
from pathlib import Path


def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


def tsv(path, rows):
    rows = list(rows)
    if not rows:
        path.write_text('')
        return
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fields, delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def read_fasta(path):
    seqs = {}
    name = None
    parts = []
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(parts).upper()
                name = line[1:].split()[0]
                parts = []
                require(name not in seqs, 'Duplicate reference name')
            else:
                parts.append(line.strip())
    if name is not None:
        seqs[name] = ''.join(parts).upper()
    return seqs


def fastq(path):
    with gzip.open(path, 'rb') if path.suffix == '.gz' else path.open('rb') as f:
        while True:
            h = f.readline()
            if not h:
                break
            seq, plus, q = (f.readline() for _ in range(3))
            require(
                h.startswith(b'@') and plus.startswith(b'+') and seq and q,
                f'Malformed FASTQ: {path}',
            )
            seq, q = seq.rstrip(b'\r\n'), q.rstrip(b'\r\n')
            require(
                len(seq) == len(q) > 0
                and set(seq) <= set(b'ACGTN')
                and min(q) >= 33
                and max(q) <= 126,
                f'Invalid FASTQ bases/qualities: {path}',
            )
            yield h.strip(), seq, q


def scan_fastq(path, read_length, expected=None, exact_sequence=False, allow_short=False):
    n = bases = ns = q20 = q30 = 0
    lengths = C.Counter()
    gc = C.Counter()
    qsum = [0] * read_length
    qcount = [0] * read_length
    digest = hashlib.sha256()
    mismatch = 0
    seen = set()
    for h, s, q in fastq(path):
        require(
            len(s) == read_length or (allow_short and 0 < len(s) < read_length),
            f'Unexpected read length in {path}: {len(s)}',
        )
        n += 1
        bases += len(s)
        ns += s.count(b'N')
        lengths[len(s)] += 1
        gc[round(100 * (s.count(b'G') + s.count(b'C')) / len(s))] += 1
        for i, x in enumerate(q):
            val = x - 33
            qsum[i] += val
            qcount[i] += 1
            q20 += val >= 20
            q30 += val >= 30
        digest.update(b'\n'.join((h, s, b'+', q)) + b'\n')
        if expected is not None:
            m = re.search(rb'_read(\d+)$', h)
            require(m is not None, f'Invalid INDUCE read ID {h!r}')
            ident = int(m[1])
            require(
                ident in expected and ident not in seen, f'Unknown/duplicate INDUCE read ID {ident}'
            )
            seen.add(ident)
            mismatch += exact_sequence and s != expected[ident]
    if expected is not None:
        require(seen == set(expected), 'Missing INDUCE reads')
    return dict(
        file=path.name,
        reads=n,
        bases=bases,
        unknown_bases=ns,
        unknown_fraction=ns / bases if bases else None,
        q20_fraction=q20 / bases if bases else None,
        q30_fraction=q30 / bases if bases else None,
        read_lengths=dict(lengths),
        read_gc_hist=dict(gc),
        cycle_qsum=qsum,
        cycle_count=qcount,
        content_sha256=digest.hexdigest(),
        sequence_mismatches=mismatch if exact_sequence else None,
    )


def check_mates(a, b):
    for x, y in itertools.zip_longest(fastq(a), fastq(b)):
        require(
            x is not None
            and y is not None
            and x[0].endswith(b'/1')
            and y[0].endswith(b'/2')
            and x[0][:-2] == y[0][:-2],
            'Mismatched paired-end read IDs/counts',
        )


def csv_int(path):
    with path.open() as f:
        r = csv.reader(f)
        next(r)
        return [tuple(map(int, x)) for x in r]


def induce_truth(out, fixture, seqs, read_length, controlled):
    """Use expected isolated DSBs, not the simulator's DSB output as ground truth."""
    copies = fixture['copies']
    offsets = [0]
    for x in copies:
        offsets.append(offsets[-1] + x['length'])
    cells = []
    fragments = []
    expected_reads = {}
    by_chr = C.Counter()
    by_chr_captured = C.Counter()
    for cell in range(1, fixture['cells'] + 1):
        key = f'CELL_{cell}'
        expected = {
            (r['copy_index'], r['position'], r['position'] + 1)
            for r in fixture['events']
            if r['cell'] == cell and r['kind'] == 'DSB'
        }
        observed = csv_int(out / f'{key}_dsb_blunted_ends.csv')
        obs = {(c, l, h) for g1, g2, l, h, c in observed}
        require(
            len(obs) == len(observed) and obs == expected, f'{key}: DSB coordinate oracle mismatch'
        )
        for g1, g2, l, h, c in observed:
            require(
                (g1, g2) == (offsets[c] + l, offsets[c] + h), f'{key}: DSB global/local mismatch'
            )
            by_chr[copies[c]['name']] += 1
        allowed = {(c, l, 0) for c, l, h in expected} | {(c, h, 1) for c, l, h in expected}
        seen = set()
        reads = {}
        fs = csv_int(out / f'{key}_sequenced_dsbs.csv')
        for g1, g2, start, end, c, forward, ident in fs:
            require(
                (c, start, forward) in allowed
                and (c, start, forward) not in seen
                and ident not in reads,
                f'{key}: fragment start/strand/ID mismatch',
            )
            seen.add((c, start, forward))
            require(
                0 <= c < len(copies)
                and 1 <= min(start, end) <= max(start, end) <= copies[c]['length'],
                'Fragment outside chromosome',
            )
            require(
                (g1, g2) == (offsets[c] + start, offsets[c] + end)
                and ((end >= start) if forward else (end <= start)),
                'Fragment coordinate/orientation mismatch',
            )
            length = abs(end - start) + 1
            chrom = copies[c]['name']
            by_chr_captured[chrom] += 1
            if controlled:
                require(length == 200, 'Controlled fragment length mismatch')
            # The controlled fixture has no base lesions near DSBs and Phred 79 with zero indels.
            if forward:
                want = seqs[chrom][start - 1 : start - 1 + read_length]
            else:
                want = seqs[chrom][start - read_length : start][::-1].translate(
                    str.maketrans('ACGT', 'TGCA')
                )
            reads[ident] = want.encode()
            fragments.append(
                dict(
                    cell=key,
                    read_id=ident,
                    chromosome=chrom,
                    copy_index=c,
                    start_1based=start,
                    end_1based=end,
                    forward=bool(forward),
                    length=length,
                )
            )
        if controlled:
            require(seen == allowed, f'{key}: did not capture every eligible end')
        expected_reads[key] = reads
        cells.append(
            dict(
                cell=key,
                dsbs=len(expected),
                eligible_ends=2 * len(expected),
                captured=len(fs),
                capture_fraction=len(fs) / (2 * len(expected)),
            )
        )
    return dict(
        cells=cells,
        fragments=fragments,
        chromosomes=[
            dict(chromosome=k, dsbs=v, captured=by_chr_captured[k]) for k, v in by_chr.items()
        ],
    ), expected_reads


def cigar_reference_length(cigar):
    return sum(int(n) for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar) if op in 'MDN=X')


def alignment_stats(lines, truth=None, tolerance=2):
    """Primary alignments only; observed aligned 5' end (no soft-clip extrapolation)."""
    counts = C.Counter()
    mapq = C.Counter()
    inserts = C.Counter()
    deltas = C.Counter()
    chroms = C.Counter()
    seen = set()
    for line in lines:
        if line.startswith('@'):
            continue
        x = line.rstrip('\n').split('\t')
        require(len(x) >= 11, 'Malformed SAM')
        name, flag, chrom, pos, mq, cigar = x[:6]
        flag = int(flag)
        pos = int(pos)
        mq = int(mq)
        if flag & (256 | 2048):
            counts['nonprimary'] += 1
            continue
        counts['primary'] += 1
        rec = None
        if truth is not None:
            match = re.search(r'_read(\d+)$', name)
            require(match is not None, 'Unrecognized INDUCE SAM ID')
            ident = int(match[1])
            require(
                ident in truth and ident not in seen, 'Unexpected or duplicate primary INDUCE ID'
            )
            seen.add(ident)
            rec = truth[ident]
        if flag & 4:
            counts['unmapped'] += 1
            continue
        counts['mapped'] += 1
        mapq[mq] += 1
        chroms[chrom] += 1
        if mq >= 20:
            counts['mapq20'] += 1
        if flag & 2:
            counts['proper_pair_reads'] += 1
        if flag & 64 and flag & 2 and int(x[8]):
            inserts[abs(int(x[8]))] += 1
        if 'S' in cigar:
            counts['soft_clipped'] += 1
        if rec is not None:
            forward = not bool(flag & 16)
            end = pos if forward else pos + cigar_reference_length(cigar) - 1
            if chrom != rec['chromosome'] or forward != rec['forward']:
                counts['wrong_contig_or_strand'] += 1
                continue
            counts['correct_contig_strand'] += 1
            delta = end - rec['start_1based']
            deltas[delta] += 1
            if delta == 0:
                counts['exact_end'] += 1
            if abs(delta) <= tolerance:
                counts['within_tolerance'] += 1
            if mq >= 20 and abs(delta) <= tolerance:
                counts['within_tolerance_mapq20'] += 1
    if truth is not None:
        require(seen == set(truth), 'Missing primary SAM records for INDUCE truth')
    return dict(
        counts=dict(counts),
        mapq=dict(mapq),
        insert_sizes=dict(inserts),
        break_end_delta=dict(deltas),
        mapped_by_chromosome=dict(chroms),
        end_tolerance_bp=tolerance if truth is not None else None,
    )
