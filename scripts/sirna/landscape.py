#!/usr/bin/env python3
"""Genome-wide DNA methylation of 100-bp bins by 24-nt siRNA coverage and copy class (all 24-nt reads, high-copy
included), by gene distance, and (for paired tracks) wild type vs Pol IV-pathway mutant.

Inputs:
  --bins DIR      PREFIX.bins of copy_landscape.py (per contig: r1, r2, r3, rdep, n1, n2, n3 per bin)
  --track N=DIR   methylation tracks (meth_tracks.py / bs_tracks.py format); the first one defines CHG strata
  --blocks        release blocks TSV (chrom, 1-based start, end, mutant_label)
  --results       ShortStack Results.txt files (all clusters, any size class)
  --gff           genes (GFF3 'gene'); --rename / --exclude-attr as in gene_context.py
Bin classes:
  region   dep block / other block (independent, intermediate, not testable) / other cluster / none
  sirna    none (no perfect 24-nt match) / >20 only (only sequences with more than 20 copies) /
           2-20 (no unique sequence) / unique (at least one single-copy sequence)
  gene     in gene, 1-1,000, 1,001-2,000, 2,001-5,000, >5,000 bp to the nearest gene
Outputs (PREFIX = --out):
  .reads.tsv     where the reads of each copy class lie (region x gene class), proportional reads
  .levels.tsv    per region x sirna x gene class: bins, pooled and median CG/CHG/CHH of each track
  .strat.tsv     bins outside clusters: CHH difference covered - uncovered (none), standardized over gene class x CHG
                 bin of the first track, per sirna class and track
  .paired.tsv    for --pair WT:MUT: pooled CHH (and CG, CHG) in WT and mutant per region x sirna x gene class,
                 loss = 1 - mut/WT
  .dose.tsv      bins outside clusters, CHH by deciles of 24-nt reads per bin (covered bins), per gene class
"""
from __future__ import annotations

import argparse
import os
import re

import numpy as np
import pandas as pd

CTX = {'CG': 1, 'CHG': 2, 'CHH': 3}
GCL = ['in gene', '1-1,000', '1,001-2,000', '2,001-5,000', '>5,000']


def bin_sums(path, b, nb):
    z = np.load(path)
    ctx, calls, meth = z['ctx'], z['calls'], z['meth']
    pad = nb * b - len(ctx)
    out = {}
    for c, v in CTX.items():
        m = ctx == v
        for key, arr in (('calls', calls), ('meth', meth)):
            x = np.where(m, arr, 0).astype(np.int64)
            if pad > 0:
                x = np.concatenate([x, np.zeros(pad, np.int64)])
            out[f'{c}_{key}'] = x[:nb * b].reshape(nb, b).sum(1).astype(np.int32)
    return out


def intervals_mask(iv, nb, b):
    """Bins overlapped by any interval (0-based half-open)."""
    d = np.zeros(nb + 1, np.int32)
    if len(iv):
        s = np.clip(iv[:, 0] // b, 0, nb)
        e = np.clip((iv[:, 1] - 1) // b + 1, 0, nb)
        np.add.at(d, s, 1)
        np.add.at(d, e, -1)
    return np.cumsum(d)[:nb] > 0


def read_results(paths):
    out = []
    for p in paths:
        t = pd.read_csv(p, sep='\t', usecols=['Locus'])
        m = t['Locus'].str.extract(r'^(.*):(\d+)-(\d+)$')
        out.append(pd.DataFrame({'chrom': m[0], 's': m[1].astype(np.int64) - 1, 'e': m[2].astype(np.int64)}))
    return pd.concat(out, ignore_index=True)


def gene_dist(genes, c, nb, b):
    """Distance (bp) from each bin to the nearest gene; 0 inside a gene."""
    g = genes[genes['chrom'] == c]
    if g.empty:
        return np.full(nb, np.inf)
    ing = intervals_mask(g[['s', 'e']].to_numpy(np.int64), nb, b)
    s_sorted = np.sort(g['s'].to_numpy())
    e_sorted = np.sort(g['e'].to_numpy())
    bs = np.arange(nb, dtype=np.int64) * b
    be = bs + b
    j = np.searchsorted(e_sorted, bs, side='right') - 1
    dl = np.where(j >= 0, bs - e_sorted[np.maximum(j, 0)], np.inf)
    k = np.searchsorted(s_sorted, be, side='left')
    dr = np.where(k < len(s_sorted), s_sorted[np.minimum(k, len(s_sorted) - 1)] - be, np.inf)
    d = np.minimum(np.maximum(dl, 0), np.maximum(dr, 0))
    return np.where(ing, 0, d)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bins', required=True)
    ap.add_argument('--track', nargs='+', required=True)
    ap.add_argument('--blocks', required=True)
    ap.add_argument('--results', nargs='+', required=True)
    ap.add_argument('--gff', required=True)
    ap.add_argument('--rename', nargs='*', default=[])
    ap.add_argument('--exclude-attr', default='')
    ap.add_argument('--pair', nargs='*', default=[])
    ap.add_argument('--bin', type=int, default=100)
    ap.add_argument('--min-calls', type=int, default=10)
    ap.add_argument('--min-len', type=int, default=1_000_000, help='skip contigs shorter than this')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    b = a.bin
    tracks = dict(x.split('=', 1) for x in a.track)
    first = list(tracks)[0]
    blocks = pd.read_csv(a.blocks, sep='\t', usecols=['chrom', 'start', 'end', 'mutant_label'], dtype={'chrom': str})
    blocks['s'] = blocks['start'] - 1
    blocks['e'] = blocks['end']
    clus = read_results(a.results)
    g = pd.read_csv(a.gff, sep='\t', comment='#', header=None, usecols=[0, 2, 3, 4, 8],
                    names=['chrom', 'type', 's', 'e', 'attr'], dtype={'chrom': str})
    g = g[g['type'] == 'gene'].copy()
    for r in a.rename:
        old, new = r.split(':', 1)
        g['chrom'] = np.where(g['chrom'].str.startswith(old), new + g['chrom'].str[len(old):], g['chrom'])
    g['s'] -= 1
    if a.exclude_attr:
        g = g[~g['attr'].str.contains(a.exclude_attr, case=False, na=False)]

    frames = []
    for f in sorted(os.listdir(a.bins)):
        if not f.endswith('.npz'):
            continue
        c = f[:-4]
        z = np.load(os.path.join(a.bins, f))
        nb = len(z['r1'])
        if nb * b < a.min_len:
            continue
        d = {'chrom': c, 'bin': np.arange(nb, dtype=np.int32)}
        for k in ('r1', 'r2', 'r3', 'rdep', 'n1', 'n2', 'n3'):
            d[k] = z[k]
        bl = blocks[blocks['chrom'] == c]
        dep = intervals_mask(bl.loc[bl['mutant_label'] == 'dependent', ['s', 'e']].to_numpy(np.int64), nb, b)
        oth = intervals_mask(bl.loc[bl['mutant_label'] != 'dependent', ['s', 'e']].to_numpy(np.int64), nb, b)
        cl = intervals_mask(clus.loc[clus['chrom'] == c, ['s', 'e']].to_numpy(np.int64), nb, b)
        d['region'] = np.select([dep, oth, cl], ['dep block', 'other block', 'other cluster'], 'none')
        gd = gene_dist(g, c, nb, b)
        d['gene'] = np.select([gd <= 0, gd <= 1000, gd <= 2000, gd <= 5000], GCL[:4], GCL[4])
        for name, path in tracks.items():
            p = os.path.join(path, f'{c}.npz')
            if not os.path.exists(p):
                continue
            for k, v in bin_sums(p, b, nb).items():
                d[f'{name}:{k}'] = v
        frames.append(pd.DataFrame(d))
        print('contig', c, nb, flush=True)
    D = pd.concat(frames, ignore_index=True)
    del frames
    n_any = D['n1'] + D['n2'] + D['n3']
    D['sirna'] = np.select([n_any == 0, (D['n1'] == 0) & (D['n2'] == 0), D['n1'] == 0], ['none', '>20 only', '2-20'],
                           'unique')
    D['reads'] = D['r1'] + D['r2'] + D['r3']
    for name in tracks:
        for c in CTX:
            n = D.get(f'{name}:{c}_calls')
            if n is None:
                continue
            D[f'{name}:{c}'] = np.where(n >= a.min_calls, D[f'{name}:{c}_meth'] / np.maximum(n, 1), np.nan)
    print('bins', len(D), flush=True)

    # where do reads of each copy class lie
    rows = []
    tot = {k: D[k].sum() for k in ('r1', 'r2', 'r3', 'rdep')}
    for (reg, gc), x in D.groupby(['region', 'gene']):
        r = {'region': reg, 'gene': gc, 'bins': len(x), 'genome_%': round(100 * len(x) / len(D), 2)}
        for k, lab in (('r1', 'unique'), ('r2', '2-20'), ('r3', '>20'), ('rdep', 'dep-block sequences')):
            r[f'{lab} reads %'] = round(100 * x[k].sum() / max(tot[k], 1), 2)
        rows.append(r)
    pd.DataFrame(rows).to_csv(a.out + '.reads.tsv', sep='\t', index=False)

    # levels per region x sirna x gene class
    rows = []
    for keys, x in D.groupby(['region', 'sirna', 'gene']):
        r = dict(zip(['region', 'sirna', 'gene'], keys))
        r['bins'] = len(x)
        for name in tracks:
            for c in CTX:
                col = f'{name}:{c}'
                if col not in x:
                    continue
                v = x[col]
                r[f'{col}_n'] = int(v.notna().sum())
                r[f'{col}_pooled'] = round(100 * x[f'{col}_meth'].sum() / max(x[f'{col}_calls'].sum(), 1), 2)
                r[f'{col}_median'] = round(100 * v.median(), 2) if v.notna().any() else np.nan
        rows.append(r)
    pd.DataFrame(rows).to_csv(a.out + '.levels.tsv', sep='\t', index=False)

    # outside clusters: covered vs uncovered, standardized over gene class x CHG bin (first track)
    O = D[D['region'] == 'none'].copy()
    O['chgbin'] = np.minimum((O[f'{first}:CHG'] * 10).fillna(-1).astype(int), 9)
    rows = []
    for name in tracks:
        col = f'{name}:CHH'
        if col not in O:
            continue
        ok = O[col].notna() & (O['chgbin'] >= 0)
        base = O[ok & (O['sirna'] == 'none')].groupby(['gene', 'chgbin'])[col].mean()
        for s in ('>20 only', '2-20', 'unique'):
            for gc in GCL + ['all']:
                x = O[ok & (O['sirna'] == s) & ((O['gene'] == gc) if gc != 'all' else True)]
                if len(x) < 20:
                    continue
                st = x.groupby(['gene', 'chgbin'])[col].agg(['mean', 'size'])
                st = st.join(base.rename('base'), how='inner')
                w = st['size'] / st['size'].sum()
                rows.append({'track': name, 'sirna': s, 'gene': gc, 'bins': int(st['size'].sum()),
                             'covered_mean': round(100 * (w * st['mean']).sum(), 2),
                             'uncovered_same_strata': round(100 * (w * st['base']).sum(), 2),
                             'difference': round(100 * (w * (st['mean'] - st['base'])).sum(), 2)})
    pd.DataFrame(rows).to_csv(a.out + '.strat.tsv', sep='\t', index=False)

    # paired wild type vs mutant (pooled levels over bins with calls in both)
    rows = []
    for pr in a.pair:
        wt, mu = pr.split(':')
        for keys, x in D.groupby(['region', 'sirna', 'gene']):
            for c in CTX:
                cw, cm = f'{wt}:{c}_calls', f'{mu}:{c}_calls'
                if cw not in x or cm not in x:
                    continue
                ok = (x[cw] >= a.min_calls) & (x[cm] >= a.min_calls)
                if ok.sum() < 20:
                    continue
                y = x[ok]
                lw = y[f'{wt}:{c}_meth'].sum() / y[cw].sum()
                lm = y[f'{mu}:{c}_meth'].sum() / y[cm].sum()
                rows.append({'pair': pr, 'region': keys[0], 'sirna': keys[1], 'gene': keys[2], 'context': c,
                             'bins': int(ok.sum()), 'wt_pooled': round(100 * lw, 2), 'mut_pooled': round(100 * lm, 2),
                             'loss_%': round(100 * (1 - lm / lw), 1) if lw > 0 else np.nan})
        # same, all gene classes together
        for keys, x in D.groupby(['region', 'sirna']):
            for c in CTX:
                cw, cm = f'{wt}:{c}_calls', f'{mu}:{c}_calls'
                ok = (x[cw] >= a.min_calls) & (x[cm] >= a.min_calls)
                if ok.sum() < 20:
                    continue
                y = x[ok]
                lw = y[f'{wt}:{c}_meth'].sum() / y[cw].sum()
                lm = y[f'{mu}:{c}_meth'].sum() / y[cm].sum()
                rows.append({'pair': pr, 'region': keys[0], 'sirna': keys[1], 'gene': 'all', 'context': c,
                             'bins': int(ok.sum()), 'wt_pooled': round(100 * lw, 2), 'mut_pooled': round(100 * lm, 2),
                             'loss_%': round(100 * (1 - lm / lw), 1) if lw > 0 else np.nan})
    pd.DataFrame(rows).to_csv(a.out + '.paired.tsv', sep='\t', index=False)

    # dose: outside clusters, covered bins by read deciles
    rows = []
    for name in tracks:
        col = f'{name}:CHH'
        if col not in O:
            continue
        for gc in GCL + ['all']:
            x = O[(O['sirna'] != 'none') & O[col].notna() & ((O['gene'] == gc) if gc != 'all' else True)]
            if len(x) < 100:
                continue
            q = pd.qcut(x['reads'].rank(method='first'), 10, labels=False)
            for i in range(10):
                y = x[q == i]
                rows.append({'track': name, 'gene': gc, 'decile': i + 1, 'bins': len(y),
                             'reads_min': round(float(y['reads'].min()), 3), 'reads_max': round(float(y['reads'].max()), 3),
                             'share_>20_reads': round(float(y['r3'].sum() / max(y['reads'].sum(), 1e-9)), 3),
                             'CHH_median': round(100 * y[col].median(), 2), 'CHH_mean': round(100 * y[col].mean(), 2),
                             'CHG_median': round(100 * y[f'{name}:CHG'].median(), 2)})
    pd.DataFrame(rows).to_csv(a.out + '.dose.tsv', sep='\t', index=False)
    print('done', flush=True)


if __name__ == '__main__':
    main()
