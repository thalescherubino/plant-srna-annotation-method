#!/usr/bin/env python3
"""Distance of matched places (strict_targets.py windows) and hc-siRNA blocks to genes, and CHH by gene distance.

Genes: GFF3 'gene' features. --exclude-attr PATTERN moves genes whose attributes match (case-insensitive) to a separate
'TE-related gene' set (rice MSU7: 'transposon'). --rename OLD:NEW rewrites contig-name prefixes (e.g. 'chr:' for
maize v5, 'chr:Chr' for rice MSU7).
Gene classes (by the nearest gene, 0-based half-open coordinates): in gene, 1-1,000 bp, 1,001-2,000 bp,
2,001-5,000 bp, > 5 kb. For flanking regions, 'up' = on the 5' side of the nearest gene, 'down' = 3' side.
Groups of places as in mutant_meth.py (A, B, C, D, random), plus the PacBio location class (next/near/far from
unmethylated DNA). Levels are PacBio levels from the windows table (CG, CHG, CHH; NaN when < 10 calls).

Outputs (PREFIX = --out): .windows_genes.tsv.gz, .gene_groups.tsv (share of each group per gene class, median levels),
.gene_ab.tsv (A vs B matched on gene class x CHG bin x perfect-match read quartile), .gene_vs_loc.tsv,
.blocks_genes.tsv (blocks by label and gene class: count, median PacBio CHH if --block-regions is given)
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

CLASSES = ['in gene', '1-1,000', '1,001-2,000', '2,001-5,000', '>5,000']


def load_genes(path, rename, exclude):
    g = pd.read_csv(path, sep='\t', comment='#', header=None, usecols=[0, 2, 3, 4, 6, 8],
                    names=['chrom', 'type', 's', 'e', 'strand', 'attr'], dtype={'chrom': str})
    g = g[g['type'] == 'gene'].copy()
    for r in rename:
        old, new = r.split(':', 1)
        g['chrom'] = np.where(g['chrom'].str.startswith(old), new + g['chrom'].str[len(old):], g['chrom'])
    g['s'] -= 1
    te = g['attr'].str.contains(exclude, case=False, na=False) if exclude else np.zeros(len(g), bool)
    return g[~te].reset_index(drop=True), g[te].reset_index(drop=True)


def nearest(genes, chrom, s, e):
    """Distance to the nearest gene (0 = overlap) and side ('in', 'up', 'down', '') per region."""
    n = len(chrom)
    dist = np.full(n, np.inf)
    side = np.full(n, '', dtype=object)
    for c, idx in pd.Series(np.arange(n)).groupby(np.asarray(chrom)).indices.items():
        g = genes[genes['chrom'] == c]
        if g.empty:
            continue
        g = g.sort_values('s')
        gs, ge, gst = g['s'].to_numpy(), g['e'].to_numpy(), g['strand'].to_numpy()
        runmax = np.maximum.accumulate(ge)
        ws, we = s[idx], e[idx]
        k = np.searchsorted(gs, we, side='left') - 1
        ov = (k >= 0) & (runmax[np.maximum(k, 0)] > ws)
        byend = np.argsort(ge, kind='stable')
        ge_sorted = ge[byend]
        j_left = np.searchsorted(ge_sorted, ws, side='right') - 1
        dl = np.where(j_left >= 0, ws - ge_sorted[np.maximum(j_left, 0)], np.inf)
        st_left = np.where(j_left >= 0, gst[byend][np.maximum(j_left, 0)], '')
        j_right = np.searchsorted(gs, we, side='left')
        dr = np.where(j_right < len(gs), gs[np.minimum(j_right, len(gs) - 1)] - we, np.inf)
        st_right = np.where(j_right < len(gs), gst[np.minimum(j_right, len(gs) - 1)], '')
        d = np.where(ov, 0, np.minimum(dl, dr))
        # left gene: '+' -> region is 3' (down), '-' -> 5' (up); right gene: '+' -> up, '-' -> down
        sd = np.where(dl <= dr, np.where(st_left == '+', 'down', 'up'), np.where(st_right == '+', 'up', 'down'))
        dist[idx] = d
        side[idx] = np.where(ov, 'in', sd)
    return dist, side


def gclass(d):
    return np.select([d <= 0, d <= 1000, d <= 2000, d <= 5000], CLASSES[:4], CLASSES[4])


def matched(t, pool, keys, col, rng, reps=20):
    t, pool = t[t[col].notna()], pool[pool[col].notna()]
    tk = pd.MultiIndex.from_frame(t[keys]).to_flat_index()
    pk = pd.MultiIndex.from_frame(pool[keys]).to_flat_index()
    groups = pd.Series(np.arange(len(pool))).groupby(pk.values).apply(np.array).to_dict()
    ok = np.array([k in groups and len(groups[k]) >= 5 for k in tk], bool)
    if ok.sum() < 20:
        return None
    t = t[ok]
    idx = [groups[k] for k, o in zip(tk, ok) if o]
    pc, tc = pool[col].to_numpy(), t[col].to_numpy()
    meds, diffs = [], []
    for r in range(reps):
        ti = np.arange(len(t)) if r == 0 else rng.integers(0, len(t), len(t))
        ci = np.array([idx[i][rng.integers(len(idx[i]))] for i in ti])
        c = np.median(pc[ci])
        meds.append(c)
        if r:
            diffs.append(np.median(tc[ti]) - c)
    return (len(t), 100 * np.median(tc), 100 * np.mean(meds), 100 * (np.median(tc) - np.mean(meds)),
            100 * np.percentile(diffs, 2.5), 100 * np.percentile(diffs, 97.5))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--windows', required=True)
    ap.add_argument('--gff', required=True)
    ap.add_argument('--rename', nargs='*', default=[])
    ap.add_argument('--exclude-attr', default='')
    ap.add_argument('--block-regions', help='regions.tsv.gz of region_meth.py (blocks with PacBio sums), optional')
    ap.add_argument('--out', required=True)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    genes, te_genes = load_genes(a.gff, a.rename, a.exclude_attr)
    W = pd.read_csv(a.windows, sep='\t', dtype={'chrom': str})
    s, e, ch = W['start'].to_numpy(), W['end'].to_numpy(), W['chrom'].to_numpy()
    d, side = nearest(genes, ch, s, e)
    W['gene_dist'], W['gene_side'], W['gene_class'] = d, side, gclass(d)
    if len(te_genes):
        dte, _ = nearest(te_genes, ch, s, e)
        W['in_te_gene'] = dte <= 0
    tg = W['set'] == 'target'
    ex, un = W['exact24_pos'] > 0, W['clear_n'] > 0
    W['group'] = np.select([~tg, ex & un, ex & ~un, ~ex & un], ['random', 'A', 'B', 'C'], 'D')
    W['loc'] = np.select([W['dist'] <= 0, W['dist'] <= 1000], ['next', 'near'], 'far')
    W[['set', 'chrom', 'start', 'end', 'group', 'loc', 'gene_dist', 'gene_side', 'gene_class']
      + (['in_te_gene'] if len(te_genes) else [])].to_csv(a.out + '.windows_genes.tsv.gz', sep='\t', index=False)

    rows = []
    for g in ('A', 'B', 'C', 'D', 'random'):
        x = W[W['group'] == g]
        for gc in CLASSES + ['all']:
            y = x if gc == 'all' else x[x['gene_class'] == gc]
            r = {'group': g, 'gene_class': gc, 'places': len(y), 'share_%': round(100 * len(y) / max(len(x), 1), 1)}
            if gc in CLASSES[1:3]:
                r['upstream_%'] = round(100 * (y['gene_side'] == 'up').mean(), 1) if len(y) else np.nan
            if len(te_genes):
                r['in_TE_gene_%'] = round(100 * y['in_te_gene'].mean(), 1) if len(y) else np.nan
            for c in ('CG', 'CHG', 'CHH'):
                r[f'{c}_median'] = round(100 * y[c].median(), 2) if y[c].notna().any() else np.nan
            rows.append(r)
    pd.DataFrame(rows).to_csv(a.out + '.gene_groups.tsv', sep='\t', index=False)

    P = W[tg].copy()
    P['chgbin'] = np.minimum((P['CHG'].fillna(-1) * 10).astype(int), 9)
    E = P['group'].isin(['A', 'B'])
    P['eq'] = -1
    P.loc[E, 'eq'] = pd.qcut(P.loc[E, 'exact24_reads'].rank(method='first'), 4, labels=False).astype(int)
    rows = []
    C = W[~tg].copy()
    C['chgbin'] = np.minimum((C['CHG'].fillna(-1) * 10).astype(int), 9)
    for gc in CLASSES + ['all']:
        sel = (P['gene_class'] == gc) if gc != 'all' else np.ones(len(P), bool)
        A = P[sel & (P['group'] == 'A') & P['CHG'].notna()]
        B = P[sel & (P['group'] == 'B') & P['CHG'].notna()]
        r = matched(A, B, ['gene_class', 'chgbin', 'eq'], 'CHH', rng)
        if r:
            rows.append({'comparison': 'A vs B', 'gene_class': gc, 'A_places': r[0], 'A_median': round(r[1], 2),
                         'other_median': round(r[2], 2), 'difference': round(r[3], 2), 'ci_low': round(r[4], 2),
                         'ci_high': round(r[5], 2)})
        for g in ('A', 'B'):
            x = P[sel & (P['group'] == g) & P['CHG'].notna()]
            csel = C[((C['gene_class'] == gc) if gc != 'all' else np.ones(len(C), bool)) & C['CHG'].notna()]
            r = matched(x, csel, ['gene_class', 'chgbin'], 'CHH', rng)
            if r:
                rows.append({'comparison': f'{g} vs random', 'gene_class': gc, 'A_places': r[0],
                             'A_median': round(r[1], 2), 'other_median': round(r[2], 2), 'difference': round(r[3], 2),
                             'ci_low': round(r[4], 2), 'ci_high': round(r[5], 2)})
    pd.DataFrame(rows).to_csv(a.out + '.gene_ab.tsv', sep='\t', index=False)

    ct = pd.crosstab(W.loc[tg, 'loc'], W.loc[tg, 'gene_class'], normalize='index').round(3) * 100
    ct.to_csv(a.out + '.gene_vs_loc.tsv', sep='\t')

    if a.block_regions:
        R = pd.read_csv(a.block_regions, sep='\t', dtype={'chrom': str})
        R = R[R['set'] == 'block'].copy()
        bd, bside = nearest(genes, R['chrom'].to_numpy(), R['start'].to_numpy(), R['end'].to_numpy())
        R['gene_class'] = gclass(bd)
        lvl = np.where(R['CHH_calls'] >= 10, R['CHH_meth'] / np.maximum(R['CHH_calls'], 1), np.nan)
        R['CHH'] = lvl
        out = R.groupby(['label', 'gene_class']).agg(blocks=('CHH', 'size'), chh_median=('CHH', 'median'))
        out['chh_median'] = (100 * out['chh_median']).round(2)
        out.to_csv(a.out + '.blocks_genes.tsv', sep='\t')
    print('done')


if __name__ == '__main__':
    main()
