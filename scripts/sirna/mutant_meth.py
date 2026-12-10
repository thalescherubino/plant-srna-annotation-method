#!/usr/bin/env python3
"""hc-siRNA blocks and matched places in several methylation tracks: wild type vs Pol IV-pathway mutants (bisulfite),
and calibration of one track (PacBio) against another (bisulfite).

Tracks: folders in the format of meth_tracks.py / bs_tracks.py (<chrom>.npz with calls, meth, ctx), given as NAME=DIR.
Regions:
  blocks   release blocks table (id, chrom, 1-based start, end, mutant_label, phas24)
  places   PREFIX.strict_windows.tsv.gz of strict_targets.py: 'target' places and their 'control:target' random places.
           Groups of target places (perfect-match reads = exact24_pos > 0; unique block siRNA = clear_n > 0):
             A  unique block siRNA (1-2 mismatches) and perfect-match reads
             B  perfect-match reads, no unique block siRNA
             C  unique block siRNA, no perfect-match reads
             D  neither (matched only by other block siRNAs, with mismatches)
           Location (dist, from the PacBio map): next = overlaps or touches unmethylated DNA, near = 1-1,000 bp,
           far = more than 1 kb.
Pairs (--pair WT:MUT) are compared region by region (regions with >= --min-calls calls in both tracks).
Calibration (--calib REF:OTHER): per --bin bp bin, levels of REF and OTHER (bins with >= --min-calls in both).

Outputs in --out: regions.tsv.gz, levels.tsv (median per set and track), paired.tsv, calibration.tsv,
ab_matched.tsv (A vs B matched on location x CHG bin x perfect-match read quartile, CHH of each track)
"""
from __future__ import annotations

import argparse
import os

import numpy as np
import pandas as pd

CTX = {'CG': 1, 'CHG': 2, 'CHH': 3}


def region_sums(track, regions):
    """Sum calls and methylated calls per context over [start, end) for each region; one track."""
    out = {f'{c}_{k}': np.zeros(len(regions), np.int64) for c in CTX for k in ('calls', 'meth')}
    for chrom, idx in regions.groupby('chrom').indices.items():
        f = os.path.join(track, f'{chrom}.npz')
        if not os.path.exists(f):
            continue
        z = np.load(f)
        ctx, calls, meth = z['ctx'], z['calls'], z['meth']
        s = regions['start'].to_numpy()[idx]
        e = np.minimum(regions['end'].to_numpy()[idx], len(ctx))
        for c, v in CTX.items():
            m = ctx == v
            for key, arr in (('calls', calls), ('meth', meth)):
                cs = np.concatenate([[0], np.cumsum(np.where(m, arr, 0), dtype=np.int64)])
                out[f'{c}_{key}'][idx] = cs[e] - cs[s]
    return out


def bin_levels(track, chrom, b):
    z = np.load(os.path.join(track, f'{chrom}.npz'))
    ctx, calls, meth = z['ctx'], z['calls'], z['meth']
    nb = -(-len(ctx) // b)
    pad = nb * b - len(ctx)
    out = {}
    for c, v in CTX.items():
        m = ctx == v
        for key, arr in (('calls', calls), ('meth', meth)):
            x = np.where(m, arr, 0).astype(np.int64)
            if pad:
                x = np.concatenate([x, np.zeros(pad, np.int64)])
            out[f'{c}_{key}'] = x.reshape(nb, b).sum(1)
    return out


def level(df, track, c, min_calls):
    n = df[f'{track}:{c}_calls']
    return np.where(n >= min_calls, df[f'{track}:{c}_meth'] / np.maximum(n, 1), np.nan)


def matched(t, pool, keys, col, rng, reps=20):
    """Median of t[col] minus the median of controls drawn from pool in the same stratum (keys); bootstrap 95% CI."""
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
    ap.add_argument('--track', nargs='+', required=True, help='NAME=DIR')
    ap.add_argument('--blocks', required=True)
    ap.add_argument('--windows', required=True)
    ap.add_argument('--pair', nargs='*', default=[], help='WT:MUT track names')
    ap.add_argument('--calib', nargs='*', default=[], help='REF:OTHER track names')
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-calls', type=int, default=10)
    ap.add_argument('--bin', type=int, default=100)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    tracks = dict(x.split('=', 1) for x in a.track)

    b = pd.read_csv(a.blocks, sep='\t', usecols=['id', 'chrom', 'start', 'end', 'mutant_label', 'phas24'],
                    dtype={'chrom': str})
    b = pd.DataFrame({'set': 'block', 'chrom': b['chrom'], 'start': b['start'] - 1, 'end': b['end'], 'name': b['id'],
                      'group': 'block:' + b['mutant_label'], 'phas24': b['phas24'], 'loc': ''})
    w = pd.read_csv(a.windows, sep='\t', dtype={'chrom': str})
    tg = w['set'] == 'target'
    e, u = w['exact24_pos'] > 0, w['clear_n'] > 0
    grp = np.select([~tg, e & u, e & ~u, ~e & u], ['random', 'A', 'B', 'C'], 'D')
    loc = np.select([w['dist'] <= 0, w['dist'] <= 1000], ['next', 'near'], 'far')
    p = pd.DataFrame({'set': np.where(tg, 'place', 'random'), 'chrom': w['chrom'], 'start': w['start'], 'end': w['end'],
                      'name': '', 'group': grp, 'phas24': '', 'loc': loc})
    for col in ('min_mm', 'exact24_reads', 'clear_reads', 'clear_minmm', 'CHG', 'CHH'):
        p[col] = w[col].to_numpy()
    R = pd.concat([b, p], ignore_index=True)
    for name, d in tracks.items():
        s = region_sums(d, R)
        for k, v in s.items():
            R[f'{name}:{k}'] = v
        print('summed', name, flush=True)
    R.to_csv(os.path.join(a.out, 'regions.tsv.gz'), sep='\t', index=False)
    for name in tracks:
        for c in CTX:
            R[f'{name}:{c}'] = level(R, name, c, a.min_calls)

    # median levels per set
    rows = []
    sets = [('block:' + x, R['group'] == 'block:' + x, None) for x in
            ('dependent', 'intermediate', 'independent', 'not_testable')]
    sets.append(('block:24-PHAS', (R['set'] == 'block') & (R['phas24'] == 'yes'), None))
    for g in ('A', 'B', 'C', 'D', 'random'):
        for lc in ('next', 'near', 'far', 'all'):
            m = (R['group'] == g) & ((R['loc'] == lc) if lc != 'all' else True)
            sets.append((f'{g}:{lc}', m, None))
    for mm in (0, 1, 2):
        sets.append((f'place min_mm {mm}:next', (R['set'] == 'place') & (R['min_mm'] == mm) & (R['loc'] == 'next'),
                     None))
    for sname, m, _ in sets:
        r = {'set': sname, 'regions': int(m.sum())}
        for name in tracks:
            for c in CTX:
                v = R.loc[m, f'{name}:{c}']
                r[f'{name}:{c}_n'] = int(v.notna().sum())
                r[f'{name}:{c}_median'] = round(100 * v.median(), 2) if v.notna().any() else np.nan
                r[f'{name}:{c}_mean'] = round(100 * v.mean(), 2) if v.notna().any() else np.nan
        rows.append(r)
    pd.DataFrame(rows).to_csv(os.path.join(a.out, 'levels.tsv'), sep='\t', index=False)

    # paired wild type vs mutant
    rows = []
    for pr in a.pair:
        wt, mu = pr.split(':')
        for sname, m, _ in sets:
            for c in CTX:
                x, y = R.loc[m, f'{wt}:{c}'], R.loc[m, f'{mu}:{c}']
                ok = x.notna() & y.notna()
                if ok.sum() < 10:
                    continue
                x, y = x[ok], y[ok]
                meth = x >= 0.05
                rows.append({'pair': pr, 'set': sname, 'context': c, 'regions': int(ok.sum()),
                             'wt_median': round(100 * x.median(), 2), 'mut_median': round(100 * y.median(), 2),
                             'wt_mean': round(100 * x.mean(), 2), 'mut_mean': round(100 * y.mean(), 2),
                             'median_change': round(100 * (y - x).median(), 2),
                             'mean_change': round(100 * (y - x).mean(), 2),
                             'wt_ge5%': int(meth.sum()),
                             'lost_half_of_wt_ge5%': round(100 * ((y[meth] <= 0.5 * x[meth]).mean()), 1)
                             if meth.any() else np.nan})
    pd.DataFrame(rows).to_csv(os.path.join(a.out, 'paired.tsv'), sep='\t', index=False)

    # A vs B, matched on location x CHG bin (PacBio) x perfect-match read quartile, CHH in each track
    P = R[R['set'] == 'place'].copy()
    P['chgbin'] = np.minimum((P['CHG'].fillna(-1) * 10).astype(int), 9)
    E = P['group'].isin(['A', 'B'])
    P['eq'] = -1
    P.loc[E, 'eq'] = pd.qcut(P.loc[E, 'exact24_reads'].rank(method='first'), 4, labels=False).astype(int)
    rows = []
    for name in tracks:
        for lc in ('next', 'near', 'far', 'all'):
            sel = (P['loc'] == lc) if lc != 'all' else np.ones(len(P), bool)
            A, B = P[sel & (P['group'] == 'A') & P['CHG'].notna()], P[sel & (P['group'] == 'B') & P['CHG'].notna()]
            r = matched(A, B, ['loc', 'chgbin', 'eq'], f'{name}:CHH', rng)
            if r:
                rows.append({'track': name, 'loc': lc, 'A_places': r[0], 'A_median': round(r[1], 2),
                             'B_matched_median': round(r[2], 2), 'difference': round(r[3], 2),
                             'ci_low': round(r[4], 2), 'ci_high': round(r[5], 2)})
    pd.DataFrame(rows).to_csv(os.path.join(a.out, 'ab_matched.tsv'), sep='\t', index=False)

    # calibration per bin
    rows = []
    for pr in a.calib:
        ref, oth = pr.split(':')
        chroms = sorted(f[:-4] for f in os.listdir(tracks[ref]) if f.endswith('.npz'))
        acc = {c: ([], []) for c in CTX}
        chg_ref = []
        for chrom in chroms:
            if not os.path.exists(os.path.join(tracks[oth], f'{chrom}.npz')):
                continue
            x, y = bin_levels(tracks[ref], chrom, a.bin), bin_levels(tracks[oth], chrom, a.bin)
            ok_all = np.ones(len(x['CG_calls']), bool)
            for c in CTX:
                ok_all &= (x[f'{c}_calls'] >= a.min_calls) & (y[f'{c}_calls'] >= a.min_calls)
            for c in CTX:
                acc[c][0].append(x[f'{c}_meth'][ok_all] / x[f'{c}_calls'][ok_all])
                acc[c][1].append(y[f'{c}_meth'][ok_all] / y[f'{c}_calls'][ok_all])
            chg_ref.append(y['CHG_meth'][ok_all] / y['CHG_calls'][ok_all])
        chg = np.concatenate(chg_ref)
        dtype = np.select([chg < 0.1, chg < 0.5], ['unmethylated (other CHG < 0.1)', 'intermediate (0.1-0.5)'],
                          'heterochromatin (other CHG >= 0.5)')
        for c in CTX:
            x, y = np.concatenate(acc[c][0]), np.concatenate(acc[c][1])
            for dn in ('all', 'unmethylated (other CHG < 0.1)', 'intermediate (0.1-0.5)',
                       'heterochromatin (other CHG >= 0.5)'):
                m = np.ones(len(x), bool) if dn == 'all' else dtype == dn
                if m.sum() < 10:
                    continue
                rows.append({'pair': pr, 'context': c, 'dna': dn, 'bins': int(m.sum()),
                             'pearson': round(float(np.corrcoef(x[m], y[m])[0, 1]), 3),
                             'spearman': round(float(pd.Series(x[m]).corr(pd.Series(y[m]), method='spearman')), 3),
                             f'{ref}_mean': round(100 * x[m].mean(), 2), f'{oth}_mean': round(100 * y[m].mean(), 2),
                             f'{ref}_median': round(100 * np.median(x[m]), 2),
                             f'{oth}_median': round(100 * np.median(y[m]), 2)})
    pd.DataFrame(rows).to_csv(os.path.join(a.out, 'calibration.tsv'), sep='\t', index=False)
    print('done', flush=True)


if __name__ == '__main__':
    main()
