#!/usr/bin/env python3
"""Read-covered cores of hc-siRNA clusters and features for flagging long cores (added 2026-12-02; step 1).

Method (proposed 2026-12-02, parameters to be chosen by the user from these distributions):
  1. core: inside each ShortStack DicerCall-24 cluster, bases whose summed-RPM 24-nt coverage (cluster_coverage.py)
     is >= depth D; covered runs separated by gaps < G nt are joined. A cluster can hold several cores.
  2. long cores: upper tail of the core-length distribution (reported at p95 / p99), not a fixed length.
  3. features per core: sub-peaks (valleys of >= V nt below fraction f of the lower flanking peak, on a
     25-nt running mean), coverage evenness (CV), multimapping share of the cluster (ShortStack XY != U),
     placement sensitivity (cluster absent from the other --mmap run), library support and strand balance.
Nothing is filtered or labelled as composite / repeat body here; this step only measures.

Usage: hc_sirna_cores.py --index cores/tomato_u.index.tsv --cov cores/tomato_u.cov.npy --candidates cand/tomato_u.tsv \
         [--only-other cand/compare_tomato.only_u.tsv] --depths 0 0.5 2 10 --gap 50 --core-depth 0.5 \
         --valley-frac 0.1 --valley-len 50 --plots 12 --out cores/tomato_u
Writes <out>.cores.tsv (cores at --core-depth), <out>.cores_summary.txt and, with --plots N, <out>.long_examples.png.
"""
import argparse
import csv
import statistics

import numpy as np


def segments(mask, gap):
    """Runs of True in mask, joining runs separated by < gap False positions. Returns [(a, b)] half-open."""
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    breaks = np.flatnonzero(np.diff(idx) > gap)
    starts = np.r_[idx[0], idx[breaks + 1]]
    ends = np.r_[idx[breaks], idx[-1]] + 1
    return list(zip(starts.tolist(), ends.tolist()))


def subpeaks(c, frac, vlen):
    """Number of sub-peaks: a valley is >= vlen consecutive positions of the 25-nt running mean that stay below
    frac * min(highest point to the left, highest point to the right)."""
    if c.size < 3 * vlen:
        return 1
    s = np.convolve(c, np.ones(25) / 25, mode='same')
    if s.max() <= 0:
        return 0
    left = np.maximum.accumulate(s)
    right = np.maximum.accumulate(s[::-1])[::-1]
    low = s < frac * np.minimum(left, right)
    n, i, L = 1, 0, s.size
    while i < L:
        if low[i]:
            j = i
            while j < L and low[j]:
                j += 1
            if j - i >= vlen and i > 0 and j < L:
                n += 1
            i = j
        else:
            i += 1
    return n


def blocks(c, frac, vlen, trim=0.1):
    """Blocks of a core: the stretches between valleys (same valley rule as subpeaks), each trimmed to the positions
    of its 25-nt running mean that reach >= trim * the block's own maximum. Returns [(a, b)] half-open, core-relative."""
    s = np.convolve(c, np.ones(25) / 25, mode='same') if c.size >= 25 else c.astype(float)
    if s.max() <= 0:
        return []
    left = np.maximum.accumulate(s)
    right = np.maximum.accumulate(s[::-1])[::-1]
    low = s < frac * np.minimum(left, right)
    cuts, i, L = [], 0, s.size
    while i < L:
        if low[i]:
            j = i
            while j < L and low[j]:
                j += 1
            if j - i >= vlen and i > 0 and j < L:
                cuts.append((i, j))
            i = j
        else:
            i += 1
    edges = [0] + [x for ab in cuts for x in ab] + [L]
    out = []
    for a, b in zip(edges[0::2], edges[1::2]):
        seg = s[a:b]
        if seg.size == 0 or seg.max() <= 0:
            continue
        keep = np.flatnonzero(seg >= trim * seg.max())
        out.append((a + int(keep[0]), a + int(keep[-1]) + 1))
    return out


def q(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, int(p / 100 * len(v)))] if v else 0


def _blk(seg, frac, vlen, abs_start, min_height=0.0):
    # min_height: absolute floor on a block's unsmoothed peak (summed RPM); decision 2026-12-03: 3
    bl = [(x, b) for x, b in blocks(seg, frac, vlen) if float(seg[x:b].max()) >= min_height]
    w = [b - x for x, b in bl]
    return {'n_blocks': len(bl), 'block_widths': ';'.join(map(str, w)),
            'median_block_width': int(statistics.median(w)) if w else 0,
            'blocks': ';'.join(f'{abs_start + x}-{abs_start + b - 1}' for x, b in bl)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--index', required=True)
    ap.add_argument('--cov', required=True)
    ap.add_argument('--candidates', required=True)
    ap.add_argument('--only-other', help='compare_cluster_sets.py only_<this mode>.tsv: clusters missing in the other mode')
    ap.add_argument('--depths', type=float, nargs='+', default=[0, 0.5, 2, 10])
    ap.add_argument('--gap', type=int, default=50)
    ap.add_argument('--core-depth', type=float, default=0.5)
    ap.add_argument('--valley-frac', type=float, default=0.3)  # decision 2026-12-03
    ap.add_argument('--min-block-height', type=float, default=3.0,
                    help='drop blocks whose peak is below this summed RPM (decision 2026-12-03: 3); cores left '
                         'with no block are dropped and counted in the summary')
    ap.add_argument('--valley-len', type=int, default=50)
    ap.add_argument('--plots', type=int, default=0)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    ix = list(csv.DictReader(open(a.index), delimiter='\t'))
    cov = np.load(a.cov, mmap_mode='r')
    cand = {r['locus']: r for r in csv.DictReader(open(a.candidates), delimiter='\t')}
    sens = set()
    if a.only_other:
        sens = {r['locus'] for r in csv.DictReader(open(a.only_other), delimiter='\t')}

    lines = [f'clusters: {len(ix)}; gap joined: < {a.gap} nt; depth in summed RPM over libraries '
             f'(one read in a 15 M-read library = 0.067)']
    for d in a.depths:
        lens, per_cl, frac_cov = [], [], []
        for r in ix:
            o, L = int(r['offset']), int(r['length'])
            c = np.asarray(cov[o:o + L])
            seg = segments(c > d if d == 0 else c >= d, a.gap)
            per_cl.append(len(seg))
            lens += [b - x for x, b in seg]
            frac_cov.append(sum(b - x for x, b in seg) / L)
        lines.append(
            f'depth {"> 0" if d == 0 else ">= " + str(d)}: cores {len(lens)} ({sum(lens) / 1e6:.2f} Mb); length median {q(lens, 50)}, '
            f'p90 {q(lens, 90)}, p95 {q(lens, 95)}, p99 {q(lens, 99)}, max {max(lens) if lens else 0}; '
            f'clusters with 0/1/2+/5+ cores: {sum(n == 0 for n in per_cl)}/{sum(n == 1 for n in per_cl)}/'
            f'{sum(n >= 2 for n in per_cl)}/{sum(n >= 5 for n in per_cl)}; '
            f'median fraction of cluster length in cores {statistics.median(frac_cov):.2f}')

    # detailed cores at --core-depth
    cores = []
    for r in ix:
        o, L, cs = int(r['offset']), int(r['length']), int(r['start'])
        c = np.asarray(cov[o:o + L], dtype=np.float64)
        tot = sum(float(r[f'rpm24_{k}']) for k in ('U', 'P', 'R', 'H', 'other'))
        mm = 1 - float(r['rpm24_U']) / tot if tot > 0 else 0.0
        cd = cand.get(r['locus'], {})
        for x, b in segments(c >= a.core_depth, a.gap):
            seg = c[x:b]
            cores.append({
                'locus': r['locus'], 'chrom': r['chrom'], 'core_start': cs + x, 'core_end': cs + b - 1,
                'core_length': b - x, 'cluster_length': L, 'mean_rpm': round(float(seg.mean()), 3),
                'max_rpm': round(float(seg.max()), 3),
                'cv': round(float(seg.std() / seg.mean()), 3) if seg.mean() > 0 else 0,
                'subpeaks': subpeaks(seg, a.valley_frac, a.valley_len), 'multimap_share': round(mm, 3),
                **_blk(seg, a.valley_frac, a.valley_len, cs + x, a.min_block_height),
                'placement_sensitive': 'yes' if r['locus'] in sens else 'no',
                'n_libraries': cd.get('n_libraries', ''), 'frac_top': cd.get('frac_top', '')})
    n_before = len(cores)
    cores = [c for c in cores if c['n_blocks'] > 0]
    lines.append(f'min block height {a.min_block_height} summed RPM: cores dropped (no block left) {n_before - len(cores)} of {n_before}')
    with open(a.out + '.cores.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(cores[0]), delimiter='\t')
        w.writeheader()
        w.writerows(cores)

    L = [c['core_length'] for c in cores]
    p95, p99 = q(L, 95), q(L, 99)
    lines.append(f'--- cores at depth >= {a.core_depth}, gap < {a.gap}: {len(cores)}; long = >= p95 ({p95} nt) or >= p99 ({p99} nt)')
    for name, sel in (('all cores', cores), (f'>= p95 ({p95} nt)', [c for c in cores if c['core_length'] >= p95]),
                      (f'>= p99 ({p99} nt)', [c for c in cores if c['core_length'] >= p99]),
                      ('>= 2 kb', [c for c in cores if c['core_length'] >= 2000])):
        if not sel:
            lines.append(f'{name}: 0')
            continue
        lines.append(
            f'{name}: n {len(sel)}; median length {q([c["core_length"] for c in sel], 50)}; '
            f'subpeaks 1/2/3+: {sum(c["subpeaks"] <= 1 for c in sel)}/{sum(c["subpeaks"] == 2 for c in sel)}/'
            f'{sum(c["subpeaks"] >= 3 for c in sel)}; median CV {q([c["cv"] for c in sel], 50)}; '
            f'median multimap share {q([c["multimap_share"] for c in sel], 50)}; '
            f'placement-sensitive {sum(c["placement_sensitive"] == "yes" for c in sel) / len(sel):.1%}; '
            f'median libraries {q([float(c["n_libraries"] or 0) for c in sel], 50):.0f}')
    allw = [int(w) for c in cores for w in c['block_widths'].split(';') if w]
    longw = [int(w) for c in cores if c['core_length'] >= p99 for w in c['block_widths'].split(';') if w]
    nb = [c['n_blocks'] for c in cores]
    lines.append(f'--- blocks (valley < {a.valley_frac} x lower flanking peak for >= {a.valley_len} nt; trimmed at 10% of block max)')
    lines.append(f'blocks: {len(allw)}; per core 1/2/3-4/5+: {sum(n == 1 for n in nb)}/{sum(n == 2 for n in nb)}/'
                 f'{sum(3 <= n <= 4 for n in nb)}/{sum(n >= 5 for n in nb)}; block width median {q(allw, 50)}, '
                 f'p10 {q(allw, 10)}, p90 {q(allw, 90)}, p99 {q(allw, 99)}')
    for name, sel in ((f'cores >= p95 ({p95} nt)', [c for c in cores if c['core_length'] >= p95]),
                      (f'cores >= p99 ({p99} nt)', [c for c in cores if c['core_length'] >= p99])):
        n2 = [c['n_blocks'] for c in sel]
        lines.append(f'{name}: blocks per core median {q(n2, 50)}; 1 block: {sum(n == 1 for n in n2)}; '
                     f'2+: {sum(n >= 2 for n in n2)}; block width median {q([int(w) for c in sel for w in c["block_widths"].split(";") if w], 50)}')
    open(a.out + '.cores_summary.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    if a.plots:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        longc = sorted([c for c in cores if c['core_length'] >= p99], key=lambda c: -c['core_length'])
        step = max(1, len(longc) // a.plots)
        ex = longc[::step][:a.plots]
        pos = {r['locus']: r for r in ix}
        n = len(ex)
        fig, axes = plt.subplots(n, 1, figsize=(10, 1.6 * n), squeeze=False)
        for ax, c in zip(axes[:, 0], ex):
            r = pos[c['locus']]
            o, cs = int(r['offset']), int(r['start'])
            x0, x1 = c['core_start'] - cs, c['core_end'] - cs + 1
            y = np.asarray(cov[o + x0:o + x1])
            ax.fill_between(np.arange(c['core_start'], c['core_end'] + 1), y, color='#1f4fbf', linewidth=0)
            ax.set_title(f"{c['chrom']}:{c['core_start']}-{c['core_end']}  {c['core_length']} nt  blocks {c['n_blocks']}  "
                         f"CV {c['cv']}  multimap {c['multimap_share']}  placement-sensitive {c['placement_sensitive']}",
                         fontsize=10, color='black', loc='left')
            for blk in c['blocks'].split(';'):
                if blk:
                    b0, b1 = map(int, blk.split('-'))
                    ax.axvspan(b0, b1, ymin=0, ymax=0.06, color='#c00000', linewidth=0)
            ax.tick_params(labelsize=9, colors='black')
            ax.set_ylabel('summed RPM', fontsize=9, color='black')
        fig.tight_layout()
        fig.savefig(a.out + '.long_examples.png', dpi=150)
        print('plot:', a.out + '.long_examples.png')


if __name__ == '__main__':
    main()
