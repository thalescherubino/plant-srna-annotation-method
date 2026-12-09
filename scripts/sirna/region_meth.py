#!/usr/bin/env python3
"""DNA methylation of hc-siRNA blocks, of the genome sites their siRNAs match, and of control regions
(methylation sprint, task 4, step 3).

Inputs: per-contig methylation tracks of meth_tracks.py (DIR/<contig>.npz: calls, meth, ctx per position), the release
blocks table, the ShortStack Results.txt files and PREFIX.sites.npz of sirna_targets.py.
Region sets:
  block      release blocks (subsets in the summary: mutant label, 24-PHAS overlap)
  c24_other  24-nt clusters (DicerCall 24) overlapping no block
  c21_22     21- and 22-nt clusters overlapping no block and no 24-nt cluster
  target     sites matched by block siRNAs outside every cluster, +- FLANK bp, merged, kept if the window overlaps no
             cluster and no block; subsets in the summary: best match (0/1/2 mismatches) and quartile of siRNA dose
             (dose = sum over the matching siRNAs of reads / number of matches)
  control:X  random regions outside every cluster and block, matched to set X (block, target, c21_22) for width
             (log2 bin) and GC fraction (+- 0.025)
Outputs (PREFIX = --out):
  PREFIX.regions.tsv.gz  one row per region: set, chrom, start (0-based), end, name, label, phas24, min_mm, dose, gc,
                         calls and methylated calls per context
  PREFIX.summary.tsv     per set: regions, then per context the pooled level, the regions with >= MIN calls and the
                         quartiles of their levels; first row = whole genome (pooled)
  PREFIX.metaplot.tsv    blocks by label and their control: 20 x 100-bp bins on each side, 10 body bins; pooled levels
"""
from __future__ import annotations

import argparse
import glob
import os
import sys
import zipfile

import numpy as np
import pandas as pd

CTX = ['CG', 'CHG', 'CHH']
NONE = 4                    # index of 'none' in sirna_targets.CLASSES
UP, BODY, STEP = 20, 10, 100


def by_contig(names):
    codes, uniq = pd.factorize(np.asarray(names, dtype=object))
    order = np.argsort(codes, kind='stable')
    bounds = np.searchsorted(codes[order], np.arange(len(uniq) + 1))
    return [(c, order[bounds[i]:bounds[i + 1]]) for i, c in enumerate(uniq)]


def merge(df, agg=()):
    """Merge overlapping [start, end) per chrom; agg = [(column, 'min' | 'sum')]; adds n (intervals merged)."""
    df = df.sort_values(['chrom', 'start'], kind='stable').reset_index(drop=True)
    s, e = df['start'].to_numpy(np.int64), df['end'].to_numpy(np.int64)
    c = pd.factorize(df['chrom'])[0]
    edges = np.r_[0, np.flatnonzero(np.diff(c)) + 1, len(df)] if len(df) else np.array([0])
    new = np.zeros(len(df), bool)
    for a, b in zip(edges[:-1], edges[1:]):
        new[a] = True
        new[a + 1:b] = s[a + 1:b] > np.maximum.accumulate(e[a:b])[:-1]
    first = np.flatnonzero(new)
    out = pd.DataFrame({'chrom': df['chrom'].to_numpy()[first], 'start': s[first],
                        'end': np.maximum.reduceat(e, first) if len(first) else e[:0]})
    for col, how in agg:
        v = df[col].to_numpy()
        out[col] = (np.minimum if how == 'min' else np.add).reduceat(v, first) if len(first) else v[:0]
    out['n'] = np.diff(np.r_[first, len(df)])
    return out


def to_iv(m):
    return {c: (g['start'].to_numpy(np.int64), g['end'].to_numpy(np.int64)) for c, g in m.groupby('chrom', sort=False)}


def overlaps(iv, chrom, start, end):
    """True where [start, end) overlaps an interval of iv (merged, sorted)."""
    res = np.zeros(len(start), bool)
    for c, rows in by_contig(chrom):
        if c in iv:
            s, e = iv[c]
            k = np.searchsorted(s, end[rows], side='left') - 1
            res[rows] = (k >= 0) & (e[np.maximum(k, 0)] > start[rows])
    return res


def npz_len(path):
    with zipfile.ZipFile(path) as z, z.open('ctx.npy') as f:
        v = np.lib.format.read_magic(f)
        hdr = np.lib.format.read_array_header_1_0(f) if v == (1, 0) else np.lib.format.read_array_header_2_0(f)
    return hdr[0][0]


def random_pool(rng, widths, lens, excl, n):
    names = np.array(list(lens), dtype=object)
    L = np.array([lens[c] for c in names], np.int64)
    out, got = [pd.DataFrame({'chrom': pd.Series([], dtype=object), 'start': np.zeros(0, np.int64),
                              'end': np.zeros(0, np.int64)})], 0
    while got < n:
        m = int((n - got) * 1.5) + 100
        w = rng.choice(widths, m)
        ci = rng.choice(len(names), m, p=L / L.sum())
        ok = L[ci] > w
        w, ci = w[ok], ci[ok]
        s = (rng.random(len(w)) * (L[ci] - w)).astype(np.int64)
        keep = ~overlaps(excl, names[ci], s, s + w)
        out.append(pd.DataFrame({'chrom': names[ci][keep], 'start': s[keep], 'end': s[keep] + w[keep]}))
        got += int(keep.sum())
    return pd.concat(out, ignore_index=True).iloc[:n]


def match(rng, tw, tg, pw, pg, tol=0.025):
    """Pool index per target: same log2 width bin, random pool region with GC within tol, else the nearest GC."""
    tb, pb = np.log2(np.maximum(tw, 1)).astype(int), np.log2(np.maximum(pw, 1)).astype(int)
    out = np.full(len(tw), -1, np.int64)
    for b in np.unique(tb):
        ti, pi = np.flatnonzero(tb == b), np.flatnonzero(pb == b)
        if not len(pi):
            continue
        o = pi[np.argsort(pg[pi], kind='stable')]
        g = pg[o]
        lo, hi = np.searchsorted(g, tg[ti] - tol), np.searchsorted(g, tg[ti] + tol, side='right')
        pick = lo + (rng.random(len(ti)) * (hi - lo)).astype(np.int64)
        near = np.clip(np.searchsorted(g, tg[ti]), 0, len(g) - 1)
        out[ti] = o[np.where(hi > lo, np.minimum(pick, len(o) - 1), near)]
    return out


def summarize(name, df, min_calls, note=''):
    row = {'set': name, 'regions': len(df), 'median_width': float(np.median(df['end'] - df['start'])) if len(df) else
           np.nan, 'note': note}
    for c in CTX:
        calls, meth = df[f'{c}_calls'].to_numpy(), df[f'{c}_meth'].to_numpy()
        ok = calls >= min_calls
        row[f'{c}_pooled'] = round(meth.sum() / max(calls.sum(), 1), 4)
        row[f'{c}_regions'] = int(ok.sum())
        q = np.quantile(meth[ok] / calls[ok], [.25, .5, .75]) if ok.any() else [np.nan] * 3
        row[f'{c}_q25'], row[f'{c}_median'], row[f'{c}_q75'] = (round(float(x), 4) for x in q)
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--meth', required=True, help='folder of meth_tracks.py')
    ap.add_argument('--blocks', required=True, help='release blocks table (TSV with id, chrom, 1-based start, end, '
                                                     'mutant_label, phas24)')
    ap.add_argument('--results', nargs='+', required=True, help='ShortStack Results.txt files')
    ap.add_argument('--sites', required=True, help='PREFIX.sites.npz of sirna_targets.py')
    ap.add_argument('--out', required=True)
    ap.add_argument('--flank', type=int, default=100)
    ap.add_argument('--min-calls', type=int, default=10)
    ap.add_argument('--max-control', type=int, default=100_000, help='targets matched per control set (sampled)')
    ap.add_argument('--pool-factor', type=int, default=10)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    log = lambda m: print(m, file=sys.stderr, flush=True)
    rng = np.random.default_rng(a.seed)

    files = {os.path.basename(p)[:-4]: p for p in glob.glob(os.path.join(a.meth, '*.npz'))}
    lens = {c: int(npz_len(p)) for c, p in files.items()}
    blk = pd.read_csv(a.blocks, sep='\t', dtype={'chrom': str, 'id': str})
    blocks = pd.DataFrame({'set': 'block', 'chrom': blk['chrom'], 'start': blk['start'].astype(np.int64) - 1,
                           'end': blk['end'].astype(np.int64), 'name': blk['id'], 'label': blk['mutant_label'],
                           'phas24': blk['phas24']})
    res = pd.concat([pd.read_csv(p, sep='\t', usecols=['Chrom', 'Start', 'End', 'DicerCall'],
                                 dtype={'Chrom': str, 'DicerCall': str}) for p in a.results], ignore_index=True)
    cl = pd.DataFrame({'chrom': res['Chrom'].to_numpy(), 'start': res['Start'].to_numpy(np.int64) - 1,
                       'end': res['End'].to_numpy(np.int64), 'dicer': res['DicerCall'].to_numpy()})
    xyz = ['chrom', 'start', 'end']
    biv = to_iv(merge(blocks[xyz]))
    excl = to_iv(merge(pd.concat([cl[xyz], blocks[xyz]])))
    c24 = merge(cl.loc[cl['dicer'] == '24', xyz])
    c24iv = to_iv(c24)
    ov = lambda iv, d: overlaps(iv, d['chrom'].to_numpy(), d['start'].to_numpy(), d['end'].to_numpy())
    c24 = c24[~ov(biv, c24)].drop(columns='n').assign(set='c24_other')
    c2122 = merge(cl.loc[cl['dicer'].isin(['21', '22']), xyz])
    c2122 = c2122[~(ov(biv, c2122) | ov(c24iv, c2122))].drop(columns='n').assign(set='c21_22')

    z = np.load(a.sites)
    m = z['cls'] == NONE
    st = pd.DataFrame({'chrom': z['contigs'][z['contig'][m]].astype(object),
                       'start': np.maximum(z['start'][m] - a.flank, 0), 'end': z['start'][m] + 24 + a.flank,
                       'min_mm': z['min_mm'][m].astype(np.int64), 'dose': z['reads_shared'][m]})
    tw = merge(st, [('min_mm', 'min'), ('dose', 'sum')])
    n0 = len(tw)
    tw = tw[tw['chrom'].isin(list(lens))]
    tw = tw[~ov(excl, tw)].rename(columns={'n': 'n_sites'}).assign(set='target')
    log(f'target sites outside clusters {m.sum()}; windows {n0}; on tracked contigs, off clusters and blocks {len(tw)}')

    sets = [blocks, c24, c2122, tw]
    for name, d in (('block', blocks), ('target', tw), ('c21_22', c2122)):
        k = min(len(d), a.max_control) * a.pool_factor
        sets.append(random_pool(rng, (d['end'] - d['start']).to_numpy(np.int64), lens, excl, k).assign(set='pool:' + name))
    R = pd.concat(sets, ignore_index=True)
    R = R[R['chrom'].isin(list(lens))].reset_index(drop=True)
    for col, fill in (('name', ''), ('label', ''), ('phas24', ''), ('min_mm', -1), ('dose', np.nan), ('n_sites', 0)):
        R[col] = R[col].fillna(fill)
    R['min_mm'], R['n_sites'] = R['min_mm'].astype(np.int64), R['n_sites'].astype(np.int64)

    meta_groups = sorted(blocks['label'].unique()) + ['all', 'control']
    R_label = R['label'].to_numpy(dtype=object)
    vals = np.zeros((len(R), 7), np.int64)
    meta = {g: np.zeros((7, 2 * UP + BODY), np.int64) for g in meta_groups}
    tot = np.zeros(7, np.int64)
    pm = np.full(len(R), -1, np.int64)      # column of each pool:block region in the control metaplot bins
    pool_parts, n_pool = [], 0
    S, E = R['start'].to_numpy(np.int64), R['end'].to_numpy(np.int64)
    setv = R['set'].to_numpy(dtype=object)
    for c, rows in by_contig(R['chrom'].to_numpy()):
        f = np.load(files[c])
        calls, meth, ctx = f['calls'], f['meth'], f['ctx']
        L = len(ctx)
        cs = np.zeros((7, L + 1), np.int64)
        np.cumsum(ctx > 0, dtype=np.int64, out=cs[0, 1:])
        for j in range(3):
            mk = ctx == j + 1
            np.cumsum(np.where(mk, calls, 0), dtype=np.int64, out=cs[1 + j, 1:])
            np.cumsum(np.where(mk, meth, 0), dtype=np.int64, out=cs[4 + j, 1:])
        del calls, meth, ctx, f
        tot += cs[:, L]
        s, e = np.clip(S[rows], 0, L), np.clip(E[rows], 0, L)
        vals[rows] = (cs[:, e] - cs[:, s]).T
        mrows = rows[(setv[rows] == 'block') | (setv[rows] == 'pool:block')]
        if len(mrows):
            s0, e0 = S[mrows], E[mrows]
            edges = np.concatenate([s0[:, None] - STEP * np.arange(UP, -1, -1)[None, :],
                                    s0[:, None] + ((e0 - s0)[:, None] * np.arange(1, BODY)[None, :]) // BODY,
                                    e0[:, None] + STEP * np.arange(UP + 1)[None, :]], axis=1)
            D = np.diff(cs[:, np.clip(edges, 0, L)], axis=2)           # (7, regions, bins)
            isb = setv[mrows] == 'block'
            for g in meta_groups[:-2]:
                meta[g] += D[:, isb & (R_label[mrows] == g)].sum(1)
            meta['all'] += D[:, isb].sum(1)
            pr = mrows[~isb]                    # pool regions join the control metaplot once matched
            pm[pr] = n_pool + np.arange(len(pr))
            pool_parts.append(D[:, ~isb])
            n_pool += len(pr)
        log(f'{c}: {len(rows)} regions')
        del cs
    R['_pm'] = pm
    w = np.maximum(np.minimum(E, R['chrom'].map(lens).to_numpy(np.int64)) - np.maximum(S, 0), 1)
    R['gc'] = np.round(vals[:, 0] / w, 4)
    for j, c in enumerate(CTX):
        R[f'{c}_calls'], R[f'{c}_meth'] = vals[:, 1 + j], vals[:, 4 + j]
    pool_bins = np.concatenate(pool_parts, axis=1) if pool_parts else np.zeros((7, 0, 2 * UP + BODY), np.int64)

    out = [R[~R['set'].str.startswith('pool:')]]
    for name in ('block', 'target', 'c21_22'):
        t = R[R['set'] == name]
        if len(t) > a.max_control:
            t = t.iloc[np.sort(rng.choice(len(t), a.max_control, replace=False))]
        p = R[(R['set'] == 'pool:' + name) & (R['gc'] > 0)]
        idx = match(rng, (t['end'] - t['start']).to_numpy(), t['gc'].to_numpy(),
                    (p['end'] - p['start']).to_numpy(), p['gc'].to_numpy())
        chosen = p.iloc[idx[idx >= 0]]
        out.append(chosen.assign(set='control:' + name))
        if name == 'block':
            meta['control'] += pool_bins[:, chosen['_pm'].to_numpy(np.int64)].sum(1)
    R = pd.concat(out, ignore_index=True).drop(columns=['_pm'], errors='ignore')
    R.to_csv(a.out + '.regions.tsv.gz', sep='\t', index=False)

    rows = [{'set': 'genome', 'regions': len(lens), 'median_width': np.nan, 'note': 'all tracked contigs',
             **{f'{c}_pooled': round(tot[4 + j] / max(tot[1 + j], 1), 4) for j, c in enumerate(CTX)}}]
    B = R[R['set'] == 'block']
    rows.append(summarize('block:all', B, a.min_calls))
    for g in sorted(B['label'].unique()):
        rows.append(summarize(f'block:{g}', B[B['label'] == g], a.min_calls))
    rows.append(summarize('block:phas24', B[B['phas24'] == 'yes'], a.min_calls))
    rows.append(summarize('control:block', R[R['set'] == 'control:block'], a.min_calls))
    rows.append(summarize('c24_other', R[R['set'] == 'c24_other'], a.min_calls))
    rows.append(summarize('c21_22', R[R['set'] == 'c21_22'], a.min_calls))
    rows.append(summarize('control:c21_22', R[R['set'] == 'control:c21_22'], a.min_calls))
    T = R[R['set'] == 'target']
    rows.append(summarize('target:all', T, a.min_calls))
    for mm in range(3):
        rows.append(summarize(f'target:mm{mm}', T[T['min_mm'] == mm], a.min_calls))
    if len(T):
        q = np.quantile(T['dose'], [0, .25, .5, .75, 1])
        qb = np.clip(np.searchsorted(q[1:-1], T['dose'].to_numpy(), side='right'), 0, 3)
        for i in range(4):
            rows.append(summarize(f'target:dose_q{i + 1}', T[qb == i], a.min_calls,
                                  note=f'dose {q[i]:.3g}-{q[i + 1]:.3g}'))
    rows.append(summarize('control:target', R[R['set'] == 'control:target'], a.min_calls))
    pd.DataFrame(rows).to_csv(a.out + '.summary.tsv', sep='\t', index=False)

    pos = ([f'up{(UP - i) * STEP}' for i in range(UP)] + [f'body{i + 1}' for i in range(BODY)] +
           [f'down{(i + 1) * STEP}' for i in range(UP)])
    mp = [{'group': g, 'bin': i, 'pos': pos[i], **{f'{c}_level': round(meta[g][4 + j, i] / max(meta[g][1 + j, i], 1), 4)
                                                   for j, c in enumerate(CTX)},
           **{f'{c}_calls': int(meta[g][1 + j, i]) for j, c in enumerate(CTX)}}
          for g in meta_groups for i in range(2 * UP + BODY)]
    pd.DataFrame(mp).to_csv(a.out + '.metaplot.tsv', sep='\t', index=False)
    log(pd.DataFrame(rows).to_string(index=False))


if __name__ == '__main__':
    main()
