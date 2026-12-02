#!/usr/bin/env python3
"""24-nt hc-siRNA candidate loci from a ShortStack 4 run (added 2026-12-02; rice, tomato, maize).

Decisions (docs/decisions.md, 2026-12-01/02): 24-nt hc-siRNAs only; ShortStack's own alignment (1 mismatch,
--mmap u); candidates are ShortStack clusters with DicerCall 24; overlaps with 24-PHAS loci are LABELLED, not
deleted (no MIR-overlap rule yet: the MIR annotations are not trusted enough). Nothing is filtered here; the table
carries the evidence and the summary shows its distributions so cut-offs can be chosen later.

Inputs:
  --results   ShortStack Results.txt          --counts    ShortStack Counts.txt (reads per locus per library)
  --manifest  library_manifest.tsv of the frozen library set (library_id, organ, reads kept per library)
  --phas      optional 24-PHAS GFF/BED/TSV files (Phasis <P>_PHAS.gff, combined outputs); repeatable, label=path
  --min-rpm   per-library support threshold in reads per million kept reads (default 1)
Output (<out>.tsv), one row per DicerCall-24 cluster:
  locus chrom start end length reads distinct_seqs frac_top strand major_rna frac_21 frac_22 frac_23 frac_24
  shortstack_mirna (ShortStack's own call, informational only) n_libraries n_organs organs max_rpm
  phas_overlap (labels of overlapping 24-PHAS sets, ';'-joined, empty if none) phas_overlap_bp
and <out>.summary.txt with counts and length / support / overlap distributions.

Usage: hc_sirna_candidates.py --results Results.txt --counts Counts.txt --manifest library_manifest.tsv \
         [--phas per_library=24_PHAS.gff --phas combined=24_results_combined/24_PHAS.gff] --out hc_sirna/rice
"""
import argparse
import bisect
import collections
import csv
import os
import statistics


def read_phas(path):
    """Intervals (chrom, start, end), 1-based inclusive, from a GFF, BED or TSV with chrom/start/end columns."""
    iv = []
    with open(path) as fh:
        first = fh.readline()
        fh.seek(0)
        if path.endswith(('.gff', '.gff3')):
            for line in fh:
                if line.startswith('#') or not line.strip():
                    continue
                f = line.rstrip('\n').split('\t')
                iv.append((f[0], int(f[3]), int(f[4])))
        elif path.endswith('.bed'):
            for line in fh:
                if line.startswith(('#', 'track')) or not line.strip():
                    continue
                f = line.split('\t')
                iv.append((f[0], int(f[1]) + 1, int(f[2])))
        else:
            r = csv.DictReader(fh, delimiter='\t')
            keys = {k.lower(): k for k in r.fieldnames}
            c = keys.get('achr') or keys.get('chrom') or keys.get('chromosome')
            s, e = keys.get('start') or keys.get('start_1based'), keys.get('end') or keys.get('end_1based')
            if not (c and s and e):
                raise SystemExit(f'{path}: need chrom/start/end columns (first line: {first.strip()[:80]})')
            for row in r:
                iv.append((row[c], int(float(row[s])), int(float(row[e]))))
    by = collections.defaultdict(list)
    for c, s, e in iv:
        by[c].append((s, e))
    index = {}
    for c, v in by.items():
        v.sort()
        index[c] = ([x for x, _ in v], v, max(e - s + 1 for s, e in v))
    return index


def overlap_bp(index, chrom, s, e):
    """Largest overlap (bp) of [s, e] with any interval on chrom."""
    if chrom not in index:
        return 0
    starts, iv, maxlen = index[chrom]
    bp = 0
    for a, b in iv[bisect.bisect_left(starts, s - maxlen):bisect.bisect_right(starts, e)]:
        if b >= s:
            bp = max(bp, min(b, e) - max(a, s) + 1)
    return bp


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--results', required=True)
    ap.add_argument('--counts', required=True)
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--phas', action='append', default=[], help='label=path of a 24-PHAS interval file')
    ap.add_argument('--min-rpm', type=float, default=1.0)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    man = list(csv.DictReader(open(a.manifest), delimiter='\t'))
    depth_key = next((k for k in ('kept_reads', 'total_reads', 'reads', 'n_reads') if k in man[0]), None)
    if depth_key is None:
        raise SystemExit(f'{a.manifest}: no per-library read-depth column (kept_reads/total_reads)')
    depth = {m['library_id']: float(m[depth_key]) for m in man}
    organ = {m['library_id']: m.get('organ', '') for m in man}

    phas = {}
    for spec in a.phas:
        label, _, path = spec.partition('=')
        phas[label] = read_phas(path)

    counts = {}
    with open(a.counts) as fh:
        r = csv.reader(fh, delimiter='\t')
        hdr = next(r)
        libs = hdr[3:]
        missing = [l for l in libs if l not in depth]
        if missing:
            raise SystemExit(f'libraries in Counts.txt but not in the manifest: {missing[:5]}')
        for row in r:
            counts[row[1]] = [int(x) for x in row[3:]]

    out_rows = []
    n_all = 0
    with open(a.results) as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            n_all += 1
            if row['DicerCall'] != '24':
                continue
            chrom, start, end = row['Chrom'], int(row['Start']), int(row['End'])
            reads = int(row['Reads'])
            c = counts[row['Name']]
            rpm = [n / depth[l] * 1e6 for n, l in zip(c, libs)]
            sup = [l for l, x in zip(libs, rpm) if x >= a.min_rpm]
            labels, bp = [], 0
            for label, idx in phas.items():
                o = overlap_bp(idx, chrom, start, end)
                if o:
                    labels.append(label)
                    bp = max(bp, o)
            out_rows.append({
                'locus': row['Locus'], 'chrom': chrom, 'start': start, 'end': end, 'length': int(row['Length']),
                'reads': reads, 'distinct_seqs': row['DistinctSequences'], 'frac_top': row['FracTop'],
                'strand': row['Strand'], 'major_rna': row['MajorRNA'],
                **{f'frac_{n}': round(int(row[str(n)]) / reads, 4) if reads else 0 for n in (21, 22, 23, 24)},
                'shortstack_mirna': row['MIRNA'], 'n_libraries': len(sup),
                'n_organs': len({organ[l] for l in sup}), 'organs': ';'.join(sorted({organ[l] for l in sup})),
                'max_rpm': round(max(rpm), 3) if rpm else 0,
                'phas_overlap': ';'.join(labels), 'phas_overlap_bp': bp})

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out + '.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0]), delimiter='\t')
        w.writeheader()
        w.writerows(out_rows)

    def q(v, p):
        v = sorted(v)
        return v[min(len(v) - 1, int(p / 100 * len(v)))] if v else 0

    L = [x['length'] for x in out_rows]
    N = [x['n_libraries'] for x in out_rows]
    O = [x['n_organs'] for x in out_rows]
    lines = [
        f'ShortStack clusters: {n_all}; DicerCall 24: {len(out_rows)} ({sum(L) / 1e6:.1f} Mb)',
        f'library depth column: {depth_key}; support = >= {a.min_rpm} RPM in a library; libraries: {len(libs)}',
        f'length (nt): min {min(L)}, p10 {q(L, 10)}, median {q(L, 50)}, p90 {q(L, 90)}, p99 {q(L, 99)}, max {max(L)}',
        f'clusters >= 5 kb: {sum(x >= 5000 for x in L)}; >= 10 kb: {sum(x >= 10000 for x in L)}',
        f'supporting libraries: median {statistics.median(N)}; 0: {sum(n == 0 for n in N)}; 1: {sum(n == 1 for n in N)}; '
        f'>=3: {sum(n >= 3 for n in N)}; >=10: {sum(n >= 10 for n in N)}',
        f'supporting organs: median {statistics.median(O)}; >=2: {sum(o >= 2 for o in O)}; >=4: {sum(o >= 4 for o in O)}',
        f'strand (FracTop 0.2-0.8, i.e. both strands): {sum(0.2 <= float(x["frac_top"]) <= 0.8 for x in out_rows)}',
        f'ShortStack MIRNA=Y among them (informational): {sum(x["shortstack_mirna"] == "Y" for x in out_rows)}',
    ]
    if phas:
        lines.append('24-PHAS overlap: ' + (', '.join(f'{lab}: {sum(lab in x["phas_overlap"].split(";") for x in out_rows)}'
                                                     for lab in phas)) +
                     f'; any: {sum(bool(x["phas_overlap"]) for x in out_rows)}')
    else:
        lines.append('24-PHAS overlap: not labelled yet (no --phas given)')
    open(a.out + '.summary.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
