#!/usr/bin/env python3
"""Render a static HTML/Markdown report and independent PNG figures from suite JSON."""

import argparse
import collections as C
import html
import json
from pathlib import Path
import statistics as S
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

LABELS = {
    'control': 'Control WGS',
    'sdd_mixed': 'SDD WGS',
    'mutagen': 'MutaGen WGS',
    'induce_controlled': 'INDUCE controlled',
    'induce_empirical': 'INDUCE empirical',
    'mutagen_low': 'MutaGen downsampled',
}


def render(root, r):
    root = Path(root)
    plots = root / 'plots'
    plots.mkdir(exist_ok=True)
    made = []

    def figure(name, title, xlabel, ylabel, draw):
        fig, ax = plt.subplots(figsize=(9, 5))
        draw(ax)
        ax.set_title(title)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.grid(axis='y', alpha=0.22)
        fig.tight_layout()
        fig.savefig(plots / (name + '.png'), dpi=145)
        plt.close(fig)
        made.append((name, title))

    def series(title, name, ylabel, key, scale=1):
        def draw(ax):
            for mode in dict.fromkeys(x['mode'] for x in r['performance']):
                rows = [x for x in r['performance'] if x['mode'] == mode]
                xs = sorted({x['threads'] for x in rows})
                groups = [[x[key] / scale for x in rows if x['threads'] == t] for t in xs]
                ys = [S.median(g) for g in groups]
                low = [m - min(g) for m, g in zip(ys, groups)]
                high = [max(g) - m for m, g in zip(ys, groups)]
                ax.errorbar(
                    xs, ys, yerr=[low, high], marker='o', capsize=3, label=LABELS.get(mode, mode)
                )
            ax.set_xticks(sorted({x['threads'] for x in r['performance']}))
            ax.legend(fontsize=8)

        figure(name, title, 'Requested thread budget', ylabel, draw)

    if r['performance']:
        series(
            'Simulation runtime by thread budget (median, min–max)',
            'runtime',
            'Wall time (s)',
            'wall_seconds',
        )
        series(
            'Peak RSS by thread budget (GNU time)',
            'rss',
            'Peak RSS (MiB)',
            'gnu_time_max_rss_kib',
            1024,
        )
        series('Read throughput by thread budget', 'throughput', 'Reads/s', 'reads_per_second')

        def cpu(ax):
            for mode in dict.fromkeys(x['mode'] for x in r['performance']):
                rows = [x for x in r['performance'] if x['mode'] == mode]
                xs = sorted({x['threads'] for x in rows})
                ys = [
                    S.median(
                        (x['user_cpu_seconds'] + x['system_cpu_seconds']) / x['wall_seconds']
                        for x in rows
                        if x['threads'] == t
                    )
                    for t in xs
                ]
                ax.plot(xs, ys, 'o-', label=LABELS[mode])
            ax.legend(fontsize=8)

        figure(
            'cpu',
            'CPU time / wall time (effective cores)',
            'Requested thread budget',
            'CPU seconds / wall second',
            cpu,
        )
        series(
            'Peak sampled output-tree logical bytes',
            'scratch',
            'MiB (includes final outputs)',
            'sampled_peak_output_tree_logical_bytes',
            2**20,
        )

        def trace(ax):
            import csv

            for mode, v in r['datasets'].items():
                path = root / v['path']
                f = path.parent / 'radiseq.log.samples.tsv'
                if not f.exists() or not f.stat().st_size:
                    continue
                with f.open() as fp:
                    rows = list(csv.DictReader(fp, delimiter='\t'))
                if rows:
                    ax.plot(
                        [float(x['seconds']) for x in rows],
                        [int(x['tree_rss_bytes']) / 2**20 for x in rows],
                        label=LABELS[mode],
                    )
            if ax.lines:
                ax.legend(fontsize=8)

        figure(
            'rss_trace',
            'Sampled process-tree memory over time',
            'Elapsed seconds',
            'Summed RSS (MiB)',
            trace,
        )
    datasets = r['datasets']
    wgs = [k for k in datasets if not k.startswith('induce')]
    if datasets:

        def qual(ax):
            for k, v in datasets.items():
                rows = v['fastq']
                s = np.sum([x['cycle_qsum'] for x in rows], axis=0)
                n = np.sum([x['cycle_count'] for x in rows], axis=0)
                y = np.divide(s, n, out=np.full(s.shape, np.nan, dtype=float), where=n > 0)
                ax.plot(np.arange(1, len(y) + 1), y, label=LABELS[k])
            ax.legend(fontsize=8)

        figure(
            'quality_cycles',
            'Mean Phred+33 score per sequencing cycle',
            'Read cycle',
            'Mean Phred score',
            qual,
        )

        def gc(ax):
            for k, v in datasets.items():
                h = C.Counter()
                [h.update({int(j): n for j, n in x['read_gc_hist'].items()}) for x in v['fastq']]
                n = sum(h.values())
                if n:
                    ax.plot(range(101), [100 * h[j] / n for j in range(101)], label=LABELS[k])
            if ax.lines:
                ax.legend(fontsize=8)

        figure(
            'read_gc', 'Read GC distribution (all emitted bases)', 'GC content (%)', 'Reads (%)', gc
        )

        def unknown(ax):
            names = []
            values = []
            for k, v in datasets.items():
                n = sum(x['bases'] for x in v['fastq'])
                if n:
                    names.append(LABELS[k])
                    values.append(100 * sum(x['unknown_bases'] for x in v['fastq']) / n)
            ax.bar(names, values)
            ax.tick_params(axis='x', rotation=20)

        figure('unknown_bases', 'Unknown bases in emitted reads', 'Dataset', 'N bases (%)', unknown)

        def readlength(ax):
            for k, v in datasets.items():
                h = C.Counter()
                [h.update({int(j): n for j, n in x['read_lengths'].items()}) for x in v['fastq']]
                n = sum(h.values())
                if n:
                    ax.plot(sorted(h), [100 * h[j] / n for j in sorted(h)], 'o-', label=LABELS[k])
            if ax.lines:
                ax.legend(fontsize=8)

        figure(
            'read_lengths',
            'Read length distribution (short reads allowed for empirical INDUCE)',
            'Read length (bp)',
            'Reads (%)',
            readlength,
        )
    if wgs:

        def coverage(ax):
            for k in wgs:
                grouped = C.Counter()
                for x in datasets[k]['fastq']:
                    grouped[x['file'].split('_R')[0]] += x['bases']
                ax.plot(
                    range(len(grouped)),
                    [n / r['diploid_bp'] for n in grouped.values()],
                    'o-',
                    label=LABELS[k],
                )
            ax.axhline(r['config']['coverage'], ls='--', label='Requested nominal depth')
            ax.legend(fontsize=8)

        figure(
            'raw_coverage',
            'Raw emitted bases / diploid genome length',
            'Output cell index (not biological ID)',
            'Nominal depth (×)',
            coverage,
        )
    if 'sdd_mixed' in datasets:
        rows = datasets['sdd_mixed']['sdd_edit_maps']

        def frag(ax):
            x = np.arange(len(rows))
            ax.bar(x - 0.18, [v['records'] for v in rows], 0.36, label='Observed strand records')
            expected = 92 + 138 * r['config']['dsbs']
            ax.bar(x + 0.18, [expected] * len(rows), 0.36, label='Expected records')
            ax.set_xticks(x, [v['cell'].replace('.fa', '') for v in rows])
            ax.legend()

        figure(
            'sdd_fragmentation',
            'SDD strand-fragmentation oracle',
            'Biological cell',
            'Strand records',
            frag,
        )
        fixture = json.loads((root / 'fixture.json').read_text())
        counts = C.Counter((v['chromosome'], v['kind']) for v in fixture['events'])
        names = list(dict.fromkeys(x['name'] for x in fixture['copies']))

        def damage(ax):
            for kind in ('DSB', 'SSB', 'BASE'):
                ax.plot(names, [counts[(n, kind)] for n in names], marker='.', label=kind)
            ax.tick_params(axis='x', rotation=60)
            ax.legend()

        figure(
            'sdd_damage',
            'Injected SDD damage clusters (fixture truth)',
            'Reference chromosome',
            'Clusters across cells and copies',
            damage,
        )
    if 'mutagen' in datasets:
        events = datasets['mutagen']['mutation_events']
        types = sorted({e['type'] for e in events})
        figure(
            'mutation_counts',
            'Generated MutaGen truth by biological event type',
            'Truth events',
            'Mutation type',
            lambda ax: ax.barh(types, [sum(e['type'] == k for e in events) for k in types]),
        )

        def sizes(ax):
            for k in types:
                vals = [e['size_bp'] for e in events if e['type'] == k and e['size_bp'] > 0]
                if vals:
                    ax.hist(vals, bins=np.logspace(0, 5, 31), histtype='step', label=k)
            ax.set_xscale('log')
            ax.legend(fontsize=8)

        figure(
            'mutation_sizes',
            'MutaGen event sizes (max component length for paired events)',
            'Length (bp, log scale)',
            'Event count',
            sizes,
        )
        if r.get('matched_low'):

            def low(ax):
                x = np.arange(len(r['matched_low']))
                ax.bar(
                    x - 0.18, [v['high_pairs'] for v in r['matched_low']], 0.36, label='Original'
                )
                ax.bar(
                    x + 0.18,
                    [v['low_pairs'] for v in r['matched_low']],
                    0.36,
                    label='Matched downsample',
                )
                ax.set_xticks(x)
                ax.legend()

            figure(
                'matched_pairs',
                'Paired-end matched coverage experiment',
                'Cell index',
                'Read pairs',
                low,
            )
    induces = [k for k in datasets if k.startswith('induce')]
    if induces:

        def capture(ax):
            for k in induces:
                rows = datasets[k]['induce']['cells']
                ax.plot(
                    [x['cell'] for x in rows],
                    [100 * x['capture_fraction'] for x in rows],
                    'o-',
                    label=LABELS[k],
                )
            ax.set_ylim(0, 105)
            ax.legend()

        figure(
            'induce_capture',
            'Captured ends / two ends per known isolated DSB',
            'Cell',
            'Capture (%)',
            capture,
        )

        def flen(ax):
            for k in induces:
                vals = [x['length'] for x in datasets[k]['induce']['fragments']]
                if vals:
                    ax.hist(vals, bins=30, histtype='step', label=LABELS[k])
            if ax.get_legend_handles_labels()[0]:
                ax.legend()

        figure(
            'induce_fragments',
            'Captured genomic fragment lengths (excluding adapters)',
            'Length (bp)',
            'Captured ends',
            flen,
        )

        def chrom(ax):
            for k in induces:
                rows = datasets[k]['induce']['chromosomes']
                ax.plot(
                    [x['chromosome'] for x in rows],
                    [100 * x['captured'] / (2 * x['dsbs']) for x in rows],
                    '.-',
                    label=LABELS[k],
                )
            ax.tick_params(axis='x', rotation=60)
            ax.set_ylim(0, 105)
            ax.legend()

        figure(
            'induce_chromosomes',
            'Capture efficiency by chromosome',
            'Reference chromosome',
            'Captured ends (%)',
            chrom,
        )
    aligned = {k: v['alignment'] for k, v in datasets.items() if v.get('alignment')}
    if r.get('matched_low_alignment'):
        aligned['mutagen_low'] = r['matched_low_alignment']
    if aligned:

        def mapping(ax):
            for i, (k, v) in enumerate(aligned.items()):
                counts = C.Counter()
                [counts.update(x['counts']) for x in v]
                n = counts['primary']
                ax.bar(i, 100 * counts['mapped'] / n if n else 0)
            ax.set_xticks(
                range(len(aligned)), [LABELS[k] for k in aligned], rotation=25, ha='right'
            )
            ax.set_ylim(0, 105)

        figure('mapping', 'Primary alignment mapping rate', 'Dataset', 'Mapped (%)', mapping)

        def depth(ax):
            for k, v in aligned.items():
                if k.startswith('induce'):
                    continue
                g = C.defaultdict(list)
                for cell in v:
                    for c in cell['coverage']:
                        g[c['#rname']].append(float(c['meandepth']))
                if g:
                    ax.plot(list(g), [S.mean(x) for x in g.values()], '.-', label=LABELS[k])
            ax.tick_params(axis='x', rotation=60)
            if ax.lines:
                ax.legend(fontsize=8)

        figure(
            'aligned_depth',
            'Mean aligned depth by chromosome (samtools coverage)',
            'Reference chromosome',
            'Mean depth (×)',
            depth,
        )

        def mapq(ax):
            for k, v in aligned.items():
                h = C.Counter()
                [h.update({int(j): n for j, n in x['mapq'].items()}) for x in v]
                n = sum(h.values())
                if n:
                    ax.plot(sorted(h), [100 * h[j] / n for j in sorted(h)], '.-', label=LABELS[k])
            if ax.lines:
                ax.legend(fontsize=8)

        figure(
            'mapq', 'Mapping quality among mapped primary reads', 'MAPQ', 'Mapped reads (%)', mapq
        )

        def insert(ax):
            for k, v in aligned.items():
                h = C.Counter()
                [h.update({int(j): n for j, n in x['insert_sizes'].items()}) for x in v]
                if h:
                    ax.hist(
                        list(h),
                        weights=list(h.values()),
                        bins=np.linspace(0, 1000, 51),
                        histtype='step',
                        label=LABELS[k],
                        density=True,
                    )
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=8)

        if any(any(x['insert_sizes'] for x in v) for v in aligned.values()):
            figure(
                'insert_size',
                'Proper-pair template length (1–1000 bp display range)',
                'Absolute TLEN (bp)',
                'Density in display range',
                insert,
            )

        def delta(ax):
            for k, v in aligned.items():
                if not k.startswith('induce'):
                    continue
                h = C.Counter()
                [h.update({int(j): n for j, n in x['break_end_delta'].items()}) for x in v]
                if h:
                    ax.plot(sorted(h), [h[j] for j in sorted(h)], 'o-', label=LABELS[k])
            if ax.lines:
                ax.legend(fontsize=8)

        if any(k.startswith('induce') for k in aligned):
            figure(
                'induce_end_error',
                'Aligned 5′ coordinate minus true captured end (correct contig/strand only)',
                'Signed coordinate error (bp)',
                'Read count',
                delta,
            )
    variants = r.get('variant_calling', {})
    metrics = []
    for name, data in variants.items():
        for tier, rows in data.get('metrics', {}).items():
            for row in rows:
                metrics.append(dict(dataset=name, tier=tier, **row))
    if metrics:
        for category in ('indels_1_to_max', 'structural_variants'):
            rows = [
                x
                for x in metrics
                if x['category'] == category and x['dataset'] != 'negative_control'
            ]
            if not rows:
                continue

            def pr(ax):
                for name in dict.fromkeys(x['dataset'] for x in rows):
                    x = [
                        v
                        for v in rows
                        if v['dataset'] == name
                        and v.get('sensitivity') not in ('', None)
                        and v.get('precision') not in ('', None)
                    ]
                    if x:
                        ax.plot(
                            [float(v['precision']) for v in x],
                            [float(v['sensitivity']) for v in x],
                            'o-',
                            label=name,
                        )
                    for v in x:
                        ax.annotate(
                            v['tier'], (float(v['precision']), float(v['sensitivity'])), fontsize=7
                        )
                ax.set_xlim(0, 1.03)
                ax.set_ylim(0, 1.03)
                if ax.lines:
                    ax.legend()

            figure(
                'caller_' + category,
                'Cohort-site caller precision vs truth-event sensitivity: ' + category,
                'Prediction-cluster precision',
                'Truth-event sensitivity',
                pr,
            )
    # Per-event detection is independently available from the established evaluator.
    import csv

    event_rows = []
    for name in ('mutated_high', 'matched_low'):
        f = (
            root
            / 'results'
            / name
            / 'truth_metrics'
            / 'one_read'
            / 'truth_event_detection_matrix.csv'
        )
        if f.is_file():
            with f.open() as fp:
                event_rows.extend(dict(dataset=name, **v) for v in csv.DictReader(fp))
    if event_rows:

        def event_detection(ax):
            types = sorted({x['mutation_type'] for x in event_rows})
            names = list(dict.fromkeys(x['dataset'] for x in event_rows))
            x = np.arange(len(types))
            width = 0.75 / len(names)
            for j, name in enumerate(names):
                values = []
                for k in types:
                    rows = [
                        v for v in event_rows if v['dataset'] == name and v['mutation_type'] == k
                    ]
                    values.append(
                        sum(int(v['detected__UNION']) for v in rows) / len(rows) if rows else np.nan
                    )
                ax.bar(x + (j - (len(names) - 1) / 2) * width, values, width, label=name)
            ax.set_xticks(x, types, rotation=25, ha='right')
            ax.set_ylim(0, 1.05)
            ax.legend()

        figure(
            'event_type_recovery',
            'Union recovery by mutation type (one-read tier)',
            'Truth event type',
            'Sensitivity',
            event_detection,
        )

        def size_recovery(ax):
            for name in dict.fromkeys(x['dataset'] for x in event_rows):
                rows = [
                    v
                    for v in event_rows
                    if v['dataset'] == name
                    and v['mutation_type'] in ('short_insertion', 'short_deletion')
                    and v['truth_length_bp']
                ]
                g = C.defaultdict(list)
                for v in rows:
                    g[int(v['truth_length_bp'])].append(int(v['detected__UNION']))
                if g:
                    ax.plot(sorted(g), [S.mean(g[i]) for i in sorted(g)], 'o-', label=name)
            ax.set_ylim(0, 1.05)
            ax.set_xticks(range(1, 11))
            if ax.lines:
                ax.legend()

        figure(
            'indel_size_recovery',
            'Short-indel truth recovery by length (one-read tier)',
            'Indel length (bp)',
            'Sensitivity',
            size_recovery,
        )
    from diagnostics import tsv

    tsv(root / 'variant_metrics.tsv', metrics)
    tsv(root / 'caller_event_detection.tsv', event_rows)
    tsv(
        root / 'fastq_qc.tsv',
        [
            dict(dataset=k, **{n: v for n, v in x.items() if not isinstance(v, (dict, list))})
            for k, d in datasets.items()
            for x in d['fastq']
        ],
    )
    tsv(root / 'sdd_fragmentation.tsv', datasets.get('sdd_mixed', {}).get('sdd_edit_maps', []))
    tsv(root / 'mutation_events.tsv', datasets.get('mutagen', {}).get('mutation_events', []))
    tsv(
        root / 'induce_capture.tsv',
        [dict(dataset=k, **v) for k in induces for v in datasets[k]['induce']['cells']],
    )
    tsv(
        root / 'induce_fragments.tsv',
        [dict(dataset=k, **v) for k in induces for v in datasets[k]['induce']['fragments']],
    )
    tsv(
        root / 'alignment_summary.tsv',
        [dict(dataset=k, cell=x['cell'], **x['counts']) for k, v in aligned.items() for x in v],
    )
    tsv(
        root / 'chromosome_coverage.tsv',
        [
            dict(dataset=k, cell=x['cell'], **c)
            for k, v in aligned.items()
            for x in v
            for c in x.get('coverage', [])
        ],
    )
    lines = [
        '# RadiSeq validation report',
        '',
        f"**Status:** {r['status']}",
        f"**Bioinformatics stage:** {r['bio']}",
        f"**Executable SHA-256:** `{r['executable_sha256']}`",
        '',
        f"Synthetic reference: {r.get('haploid_reference_bp', 'n/a')} bp (source records), {r.get('diploid_bp', 'n/a')} bp (diploid cell). WGS requested coverage per cell: {r['config']['coverage']}×.",
        '',
    ]
    if r.get('error'):
        lines += ['**Failure:** ' + r['error'], '']
    lines += (
        ['## Scientific checks', '']
        + ['- ' + s for s in r['checks']]
        + [
            '',
            '## Performance (per simulation)',
            '',
            '| Dataset | Threads | Repeat | Wall (s) | Peak RSS (MiB) | Reads | Reads/s |',
            '|---|---:|---:|---:|---:|---:|---:|',
        ]
    )
    for x in r['performance']:
        lines.append(
            f"| {LABELS[x['mode']]} | {x['threads']} | {x['repeat']} | {x['wall_seconds']:.3f} | {x['gnu_time_max_rss_kib'] / 1024:.1f} | {x['reads']} | {x['reads_per_second']:.0f} |"
        )
    lines += [
        '',
        '## Scientific summary',
        '',
        '| Dataset | Reads | Q30 bases (%) | N bases (%) |',
        '|---|---:|---:|---:|',
    ]
    for k, v in datasets.items():
        n = sum(x['bases'] for x in v['fastq'])
        q = sum(x['bases'] * (x['q30_fraction'] or 0) for x in v['fastq'])
        unknown = sum(x['unknown_bases'] for x in v['fastq'])
        lines.append(
            f"| {LABELS[k]} | {sum(x['reads'] for x in v['fastq'])} | {100 * q / n:.3f} | {100 * unknown / n:.4f} |"
            if n
            else f'| {LABELS[k]} | 0 | n/a | n/a |'
        )
    for k in induces:
        c = datasets[k]['induce']['cells']
        lines += [
            '',
            f"- {LABELS[k]}: {sum(x['dsbs'] for x in c)} DSBs, {sum(x['captured'] for x in c)}/{sum(x['eligible_ends'] for x in c)} ends captured.",
        ]
    if aligned:
        lines += [
            '',
            '## Alignment diagnostics',
            '',
            '| Dataset | Primary reads | Mapped | MAPQ≥20 | Exact break end | Within tolerance |',
            '|---|---:|---:|---:|---:|---:|',
        ]
        for k, v in aligned.items():
            c = C.Counter()
            [c.update(x['counts']) for x in v]
            lines.append(
                f"| {LABELS[k]} | {c['primary']} | {c['mapped']} | {c['mapq20']} | {c['exact_end'] if k.startswith('induce') else 'n/a'} | {c['within_tolerance'] if k.startswith('induce') else 'n/a'} |"
            )
    if metrics:
        lines += [
            '',
            '## Variant caller diagnostics (cohort sites)',
            '',
            '| Dataset | Tier | Category | Truth | Detected | False-positive clusters | Sensitivity | Precision |',
            '|---|---|---|---:|---:|---:|---:|---:|',
        ]
        for row in metrics:
            lines.append(
                '| '
                + ' | '.join(
                    str(row.get(k, '') if row.get(k, '') != '' else 'n/a')
                    for k in (
                        'dataset',
                        'tier',
                        'category',
                        'truth_events',
                        'detected_truth_events',
                        'false_positive_prediction_clusters',
                        'sensitivity',
                        'precision',
                    )
                )
                + ' |'
            )
    if r['bio'] == 'simulation':
        lines += [
            '',
            '**Alignment, variant calling and downstream recovery were not run.** The plots below are simulation/FASTQ diagnostics only.',
        ]
    lines += ['', '## Figures', '']
    for name, title in made:
        lines.extend([f'### {title}', f'![{title}](plots/{name}.png)', ''])
    lines += [
        '## Interpretation and limitations',
        '',
        '- Synthetic random reference and isolated lesions are controlled engineering tests, not patient data or a physical dose response.',
        '- SDD strand breaks are not persistent sequence variants; do not interpret VCF sensitivity for SDD as mutation sensitivity.',
        '- INDUCE recovery uses the aligned 5′ end, with correct strand and contig. Soft clipping is not extrapolated; unmapped/wrong-strand reads stay in the denominator.',
        '- MutaGen caller evaluation is cohort-site based, not cell-genotype precision. Low coverage is matched by pair-preserving downsampling.',
        '- Timing includes reference setup, output and durability; GNU time peak RSS and sampled process-tree RSS have different meanings. Thread-sweep runs use sequential execution and can have cache-order effects.',
        '- Sampled resource guard is not a hard OS/cgroup limit.',
        '',
        'Raw diagnostics: [report.json](report.json), [performance.tsv](performance.tsv), [SDD fixture truth](sdd_truth.tsv), per-run logs and manifests.',
    ]
    (root / 'REPORT.md').write_text('\n'.join(lines) + '\n')
    # Standalone local HTML report (no remote assets or JS).
    import html as H

    tables = ''
    sections = []
    in_table = False
    for line in lines:
        if line.startswith('|'):
            cells = [H.escape(x.strip()) for x in line.strip('|').split('|')]
            if all(set(x) <= set('-: ') for x in cells):
                continue
            if not in_table:
                sections.append('<table>')
                in_table = True
                tag = 'th'
            else:
                tag = 'td'
            sections.append('<tr>' + ''.join(f'<{tag}>{x}</{tag}>' for x in cells) + '</tr>')
            continue
        if in_table:
            sections.append('</table>')
            in_table = False
        if line.startswith('!['):
            label, path = line[2:].split('](', 1)
            sections.append(
                f'<figure><img alt="{H.escape(label)}" src="{H.escape(path[:-1])}"></figure>'
            )
        elif line.startswith('#'):
            level = len(line.split(' ')[0])
            sections.append(f'<h{level}>{H.escape(line.split(" ", 1)[1])}</h{level}>')
        elif line:
            sections.append('<p>' + H.escape(line.replace('**', '')) + '</p>')
    if in_table:
        sections.append('</table>')
    (root / 'REPORT.html').write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>RadiSeq validation</title><style>body{font:16px system-ui,sans-serif;max-width:1050px;margin:2em auto;padding:0 1em;color:#243247}h1,h2{color:#153653}table{border-collapse:collapse;width:100%;font-size:.9em}td,th{border-bottom:1px solid #ddd;padding:.55em;text-align:left}th{background:#edf2f7}img{max-width:100%;height:auto}figure{margin:1em 0}p{line-height:1.5}</style><body>'
        + ''.join(sections)
        + '</body></html>'
    )


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path)
    a = p.parse_args()
    render(a.directory, json.loads((a.directory / 'report.json').read_text()))
