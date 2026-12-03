#!/usr/bin/env python3
"""Block heights and the effect of a minimum block height (added 2026-12-03, to choose the hc-siRNA rule).

For every block of hc_sirna_cores.py output (column 'blocks', absolute 1-based coordinates), takes from the coverage
store (cluster_coverage.py) the block's peak (max summed RPM, unsmoothed) and its signal (sum of per-base summed
RPM, i.e. area; area / 24 ~ reads in summed-RPM units). Then, for a grid of minimum heights, reports the share of
blocks and of signal kept and the cores left with no block:
  absolute floor   block peak >= A summed RPM (1 summed RPM ~ 1 read per million in one library, i.e. about 15 reads
                   for a 15 M-read library)
  relative floor   block peak >= R x the peak of the highest block in the same core
A block must pass both floors. Writes <out>.blocks.tsv (one row per block) and <out>.grid.txt.

Usage: block_height_grid.py --cores cores/v0.3/tomato_u.cores.tsv --index cores/tomato_u.index.tsv \
         --cov cores/tomato_u.cov.npy --out cores/v0.3/tomato_u
"""
import argparse
import csv
import collections

import numpy as np


def q(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, int(p / 100 * len(v)))] if v else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--cores', required=True)
    ap.add_argument('--index', required=True)
    ap.add_argument('--cov', required=True)
    ap.add_argument('--abs', type=float, nargs='+', default=[0, 1, 2, 5, 10, 20, 50, 100])
    ap.add_argument('--rel', type=float, nargs='+', default=[0, 0.02, 0.05, 0.1])
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    ix = {r['locus']: (int(r['offset']), int(r['start'])) for r in csv.DictReader(open(a.index), delimiter='\t')}
    cov = np.load(a.cov, mmap_mode='r')
    blocks = []  # (core_id, chrom, start, end, peak, area)
    for k, c in enumerate(csv.DictReader(open(a.cores), delimiter='\t')):
        off, cs = ix[c['locus']]
        for b in filter(None, c['blocks'].split(';')):
            s, e = map(int, b.split('-'))
            y = np.asarray(cov[off + s - cs: off + e - cs + 1], dtype=np.float64)
            blocks.append((k, c['chrom'], s, e, float(y.max()), float(y.sum())))
    core_peak = collections.defaultdict(float)
    for k, *_, pk, _ in blocks:
        core_peak[k] = max(core_peak[k], pk)
    with open(a.out + '.blocks.tsv', 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['core', 'chrom', 'start', 'end', 'width', 'peak_summed_rpm', 'area', 'peak_rel_to_core'])
        for k, ch, s, e, pk, ar in blocks:
            w.writerow([k, ch, s, e, e - s + 1, round(pk, 3), round(ar, 2), round(pk / core_peak[k], 4)])

    peaks = [b[4] for b in blocks]
    rel = [b[4] / core_peak[b[0]] for b in blocks]
    tot_area, ncore = sum(b[5] for b in blocks), len(core_peak)
    lines = [f'blocks {len(blocks)} in {ncore} cores; total signal {tot_area:.4g}',
             'block peak (summed RPM): ' + ', '.join(f'p{p} {q(peaks, p):.2f}' for p in (1, 5, 10, 25, 50, 75, 90)),
             'block peak / highest block in its core: ' + ', '.join(f'p{p} {q(rel, p):.3f}' for p in (1, 5, 10, 25, 50)),
             '', 'abs_floor  rel_floor  blocks_kept  signal_kept  cores_without_blocks  blocks_per_core_median  width_median']
    for A in a.abs:
        for R in a.rel:
            keep = [b for b, r in zip(blocks, rel) if b[4] >= A and r >= R]
            per = collections.Counter(b[0] for b in keep)
            lines.append(f'{A:>9g}  {R:>9g}  {len(keep) / len(blocks):>10.1%}  {sum(b[5] for b in keep) / tot_area:>10.2%}  '
                         f'{ncore - len(per):>20}  {q(list(per.values()), 50):>22}  {q([b[3] - b[2] + 1 for b in keep], 50):>12}')
    open(a.out + '.grid.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
