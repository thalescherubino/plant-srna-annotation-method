#!/usr/bin/env python3
"""CHH methylation of siRNA target windows and their controls, compared inside chromatin strata.

region_meth.py matches controls to target windows by width and GC only. Target windows mostly
lie in transposon DNA, so they can be more methylated than random DNA in every context. This
script compares targets and controls inside strata of
  (a) the region's own CHG methylation (heterochromatin level), and
  (b) the distance to the nearest euchromatin bin (100-bp bin with >= --min-calls CHG calls
      and CHG level < --eu, i.e. genes and other unmethylated DNA),
and estimates the CHH false-call floor: pooled CHH in bins with CG and CHG both below --eu.

Usage: target_context.py --meth DIR --regions PREFIX.regions.tsv.gz --out PREFIX
Outputs: PREFIX.context.tsv (one row per stratifier, stratum and group),
         PREFIX.floor.tsv (CHH in unmethylated, euchromatic and heterochromatic bins),
         PREFIX.dist.tsv.gz (per-region CHG, CHH and distance to euchromatin).
"""
import argparse
import os

import numpy as np
import pandas as pd

CTX = {'CG': 1, 'CHG': 2, 'CHH': 3}
DIST_BINS = [(-1, 0, '0 (overlaps)'), (0, 1000, '1-1,000'), (1000, 3000, '1,001-3,000'),
             (3000, 10000, '3,001-10,000'), (10000, np.inf, '>10,000')]
CHG_BINS = [(0, 0.2, '<0.2'), (0.2, 0.5, '0.2-0.5'), (0.5, 0.8, '0.5-0.8'), (0.8, 1.01, '>=0.8')]


def bin_sums(path, b):
    """Per-bin calls and methylated calls for each context."""
    z = np.load(path)
    ctx, calls, meth = z['ctx'], z['calls'], z['meth']
    nb = -(-len(ctx) // b)
    pad = nb * b - len(ctx)
    out = {}
    for name, c in CTX.items():
        m = ctx == c
        for key, arr in (('calls', calls), ('meth', meth)):
            v = np.where(m, arr, 0)
            if pad:
                v = np.concatenate([v, np.zeros(pad, v.dtype)])
            out[f'{name}_{key}'] = v.reshape(nb, b).sum(1, dtype=np.int64)
    return out


def nearest(starts, s, e, b):
    """Distance from [s, e) to the nearest bin [x, x + b) with x in sorted starts (0 = overlap)."""
    if len(starts) == 0:
        return np.full(len(s), np.inf)
    k = np.searchsorted(starts, e)            # bins starting before e: [0, k)
    left = np.where(k > 0, s - (starts[np.maximum(k - 1, 0)] + b), np.inf).astype(float)
    right = np.where(k < len(starts), starts[np.minimum(k, len(starts) - 1)] - e, np.inf).astype(float)
    return np.minimum(np.maximum(left, 0), right)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--meth', required=True, help='folder of meth_tracks.py (CONTIG.npz)')
    ap.add_argument('--regions', required=True, help='PREFIX.regions.tsv.gz of region_meth.py')
    ap.add_argument('--out', required=True)
    ap.add_argument('--bin', type=int, default=100)
    ap.add_argument('--min-calls', type=int, default=10)
    ap.add_argument('--eu', type=float, default=0.1, help='CHG level below which a bin is euchromatin')
    a = ap.parse_args()

    R = pd.read_csv(a.regions, sep='\t', dtype={'chrom': str})
    R = R[R['set'].isin(['target', 'control:target', 'block', 'control:block'])].reset_index(drop=True)
    R['dist'] = np.inf
    floor = {k: np.zeros(2, np.int64) for k in ('unmethylated', 'euchromatin', 'heterochromatin', 'all')}
    for chrom, idx in R.groupby('chrom').indices.items():
        path = os.path.join(a.meth, f'{chrom}.npz')
        if not os.path.exists(path):
            continue
        B = bin_sums(path, a.bin)
        ok_cg, ok_chg = B['CG_calls'] >= a.min_calls, B['CHG_calls'] >= a.min_calls
        chg = B['CHG_meth'] / np.maximum(B['CHG_calls'], 1)
        cg = B['CG_meth'] / np.maximum(B['CG_calls'], 1)
        eu = ok_chg & (chg < a.eu)
        masks = {'unmethylated': eu & ok_cg & (cg < a.eu), 'euchromatin': eu,
                 'heterochromatin': ok_chg & (chg >= 0.5), 'all': np.ones(len(chg), bool)}
        for k, m in masks.items():
            floor[k] += [B['CHH_meth'][m].sum(), B['CHH_calls'][m].sum()]
        starts = np.flatnonzero(eu).astype(np.int64) * a.bin
        R.loc[idx, 'dist'] = nearest(starts, R['start'].to_numpy(np.int64)[idx], R['end'].to_numpy(np.int64)[idx], a.bin)
        print(chrom, int(eu.sum()), 'euchromatin bins', flush=True)

    for c in CTX:
        R[c] = np.where(R[f'{c}_calls'] >= a.min_calls, R[f'{c}_meth'] / R[f'{c}_calls'].clip(lower=1), np.nan)
    blk = R['set'] == 'block'
    groups = {'target:all': R['set'] == 'target', 'target:mm0': (R['set'] == 'target') & (R['min_mm'] == 0),
              'target:mm1': (R['set'] == 'target') & (R['min_mm'] == 1),
              'target:mm2': (R['set'] == 'target') & (R['min_mm'] == 2),
              'control:target': R['set'] == 'control:target',
              'block:dependent': blk & (R['label'] == 'dependent'),
              'block:other': blk & (R['label'] != 'dependent') & (R['phas24'] != 'yes'),
              'control:block': R['set'] == 'control:block'}
    rows = []
    has = R['CHH'].notna()
    for strat, col, bins in (('distance to euchromatin (bp)', 'dist', DIST_BINS), ('own CHG level', 'CHG', CHG_BINS)):
        for lo, hi, lab in bins:
            sm = (R[col] > lo) & (R[col] <= hi) if strat.startswith('distance') else (R[col] >= lo) & (R[col] < hi)
            for g, gm in groups.items():
                m = gm & has & sm
                n_g = int((gm & has).sum())
                rows.append({'stratifier': strat, 'stratum': lab, 'group': g, 'regions': int(m.sum()),
                             'share': m.sum() / n_g if n_g else np.nan,
                             'CHH_median': R.loc[m, 'CHH'].median(),
                             'CHH_pooled': R.loc[m, 'CHH_meth'].sum() / max(R.loc[m, 'CHH_calls'].sum(), 1)})
    pd.DataFrame(rows).to_csv(a.out + '.context.tsv', sep='\t', index=False, float_format='%.4g')
    pd.DataFrame([{'bins': k, 'CHH_meth': v[0], 'CHH_calls': v[1], 'CHH_pooled': v[0] / max(v[1], 1)}
                  for k, v in floor.items()]).to_csv(a.out + '.floor.tsv', sep='\t', index=False, float_format='%.4g')
    R[['set', 'chrom', 'start', 'end', 'label', 'phas24', 'min_mm', 'dose', 'CG', 'CHG', 'CHH', 'dist']].to_csv(
        a.out + '.dist.tsv.gz', sep='\t', index=False, float_format='%.4g')


if __name__ == '__main__':
    main()
