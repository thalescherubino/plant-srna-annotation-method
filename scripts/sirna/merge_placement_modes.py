#!/usr/bin/env python3
"""Union of hc-siRNA blocks from the two ShortStack placement modes (user decision 2026-12-04).

Blocks are built separately from the --mmap u and --mmap r runs with the same rules (hc_sirna_cores.py, column
'blocks', absolute 1-based inclusive coordinates). Blocks of either mode that overlap by >= 1 nt are joined
(transitively) into one merged block spanning all of them and labelled 'both'; the others are kept and labelled
'u_only' or 'r_only'. Each merged block lists its source blocks and the cores (loci) they came from.

Writes <out>.blocks.tsv, <out>.blocks.bed (BED6, 0-based start, name = merged block id, score = 0, strand '.')
and <out>.summary.txt.

Usage: merge_placement_modes.py --u final_v03_h3/rice_u.cores.tsv --r final_v03_h3/rice_r.cores.tsv \
         --prefix rice --out union/rice
"""
import argparse
import collections
import csv


def read_blocks(path, mode):
    out = []
    for c in csv.DictReader(open(path), delimiter='\t'):
        for b in filter(None, c['blocks'].split(';')):
            s, e = map(int, b.split('-'))
            out.append((c['chrom'], s, e, mode, c['locus']))
    return out


def q(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, int(p / 100 * len(v)))] if v else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--u', required=True, help='cores.tsv from the --mmap u run')
    ap.add_argument('--r', required=True, help='cores.tsv from the --mmap r run')
    ap.add_argument('--prefix', default='hcb', help='prefix of merged block ids')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    blocks = read_blocks(a.u, 'u') + read_blocks(a.r, 'r')
    blocks.sort(key=lambda b: (b[0], b[1], b[2]))
    groups, cur, cur_end = [], [], None
    for b in blocks:
        if cur and b[0] == cur[0][0] and b[1] <= cur_end:
            cur.append(b)
            cur_end = max(cur_end, b[2])
        else:
            if cur:
                groups.append(cur)
            cur, cur_end = [b], b[2]
    if cur:
        groups.append(cur)

    rows = []
    for i, g in enumerate(groups, 1):
        modes = {b[3] for b in g}
        label = 'both' if len(modes) == 2 else f'{modes.pop()}_only'
        src = lambda m: ';'.join(f'{b[1]}-{b[2]}' for b in g if b[3] == m)
        loci = lambda m: ';'.join(sorted({b[4] for b in g if b[3] == m}))
        rows.append(dict(id=f'{a.prefix}_{i:06d}', chrom=g[0][0], start=min(b[1] for b in g), end=max(b[2] for b in g),
                         placement=label, n_u_blocks=sum(b[3] == 'u' for b in g), n_r_blocks=sum(b[3] == 'r' for b in g),
                         u_blocks=src('u'), r_blocks=src('r'), u_loci=loci('u'), r_loci=loci('r')))
    for r in rows:
        r['width'] = r['end'] - r['start'] + 1

    cols = ['id', 'chrom', 'start', 'end', 'width', 'placement', 'n_u_blocks', 'n_r_blocks', 'u_blocks', 'r_blocks',
            'u_loci', 'r_loci']
    with open(a.out + '.blocks.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    with open(a.out + '.blocks.bed', 'w') as fh:
        for r in rows:
            fh.write(f"{r['chrom']}\t{r['start'] - 1}\t{r['end']}\t{r['id']}\t0\t.\n")

    n_in = collections.Counter(b[3] for b in blocks)
    lines = [f'input blocks: u {n_in["u"]}, r {n_in["r"]}', f'merged blocks: {len(rows)}', '',
             'placement  blocks  share  bp  width_p50  width_p95']
    for lab in ('both', 'u_only', 'r_only'):
        sel = [r for r in rows if r['placement'] == lab]
        wd = [r['width'] for r in sel]
        lines.append(f'{lab:<9}  {len(sel):>6}  {len(sel) / len(rows):>5.1%}  {sum(wd):>10}  {q(wd, 50):>9}  {q(wd, 95):>9}')
    both = [r for r in rows if r['placement'] == 'both']
    multi = sum(r['n_u_blocks'] > 1 or r['n_r_blocks'] > 1 for r in both)
    lines += ['', f'"both" blocks joining > 1 block of one mode: {multi} ({multi / max(1, len(both)):.1%})']
    open(a.out + '.summary.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
