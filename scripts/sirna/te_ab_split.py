#!/usr/bin/env python3
"""A vs B places split by transposon status (follow-up of te_family.py).

For each location class and for A places inside / outside a transposon (midpoint in a TE feature), PacBio CHH of A is
compared with B places matched on:
  1. location x CHG bin x perfect-match read quartile x TE status (inside / outside);
  2. 1 + superfamily;
  3. location x CHG bin x family (read quartile dropped to keep more places);
  4. 3 + read quartile.
Each matching uses B places with the same key (at least --min-pool of them). For 3 and 4, matching 1 is also computed on
the same A places ('same A places'), so the change caused by the family key is visible.
Usage: te_ab_split.py WINDOWS_TE.tsv.gz STRICT_WINDOWS.tsv.gz OUT.tsv [--min-pool 3]
"""
import argparse

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('windows_te')
    ap.add_argument('strict_windows')
    ap.add_argument('out')
    ap.add_argument('--min-pool', type=int, default=3)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    T = pd.read_csv(a.windows_te, sep='\t', dtype={'chrom': str})
    S = pd.read_csv(a.strict_windows, sep='\t', dtype={'chrom': str}, usecols=['set', 'chrom', 'start', 'end', 'CHG',
                                                                               'CHH', 'exact24_reads'])
    assert (T['start'].to_numpy() == S['start'].to_numpy()).all() and (T['chrom'] == S['chrom']).all()
    P = pd.concat([T, S[['CHG', 'CHH', 'exact24_reads']]], axis=1)
    P = P[(P['set'] == 'target') & P['group'].isin(['A', 'B']) & P['CHG'].notna() & P['CHH'].notna()].copy()
    P['chgbin'] = np.minimum((P['CHG'] * 10).astype(int), 9)
    P['eq'] = pd.qcut(P['exact24_reads'].rank(method='first'), 4, labels=False).astype(int)
    P['te'] = np.where(P['sup'] != 'none', 'in TE', 'not in TE')
    base = ['loc', 'chgbin', 'eq', 'te']

    def matched_min(A, B, keys):
        tk = list(map(tuple, A[keys].itertuples(index=False)))
        pk = list(map(tuple, B[keys].itertuples(index=False)))
        groups = {}
        for i, k in enumerate(pk):
            groups.setdefault(k, []).append(i)
        ok = np.array([len(groups.get(k, ())) >= a.min_pool for k in tk], bool)
        if ok.sum() < 20:
            return None
        arr = {k: np.asarray(v) for k, v in groups.items() if len(v) >= a.min_pool}
        keys_ok = [k for k, o in zip(tk, ok) if o]
        tc, pc = A['CHH'].to_numpy()[ok], B['CHH'].to_numpy()
        # draw one pool member per A place: pool start offsets in one concatenated array (vectorized)
        uk = list(arr)
        pos = {k: i for i, k in enumerate(uk)}
        flat = np.concatenate([arr[k] for k in uk])
        start = np.concatenate([[0], np.cumsum([len(arr[k]) for k in uk])[:-1]])
        size = np.array([len(arr[k]) for k in uk])
        kid = np.array([pos[k] for k in keys_ok])
        meds, diffs = [], []
        for r in range(20):
            ti = np.arange(len(tc)) if r == 0 else rng.integers(0, len(tc), len(tc))
            ci = flat[start[kid[ti]] + (rng.random(len(ti)) * size[kid[ti]]).astype(np.int64)]
            c = np.median(pc[ci])
            meds.append(c)
            if r:
                diffs.append(np.median(tc[ti]) - c)
        return (int(ok.sum()), 100 * np.median(tc), 100 * np.mean(meds), 100 * (np.median(tc) - np.mean(meds)),
                100 * np.percentile(diffs, 2.5), 100 * np.percentile(diffs, 97.5)), ok

    rows = []
    for loc in ('next', 'near', 'far'):
        for te in ('in TE', 'not in TE'):
            A = P[(P['loc'] == loc) & (P['group'] == 'A') & (P['te'] == te)]
            B = P[(P['loc'] == loc) & (P['group'] == 'B')]
            plans = [('location x CHG x reads x TE status', base, None),
                     ('+ superfamily', base + ['sup'], None)]
            if te == 'in TE':
                plans += [('location x CHG x family', ['loc', 'chgbin', 'fam'], 'fam3'),
                          ('location x CHG x reads x family', ['loc', 'chgbin', 'eq', 'fam'], 'fam4')]
            for label, keys, tag in plans:
                res = matched_min(A, B, keys)
                if not res:
                    continue
                r, ok = res
                rows.append({'loc': loc, 'A_te_status': te, 'A_places_total': len(A), 'matched_on': label,
                             'A_set': 'matched A places', 'A_places': r[0], 'A_median': round(r[1], 2),
                             'B_median': round(r[2], 2), 'A_minus_B': round(r[3], 2), 'ci_low': round(r[4], 2),
                             'ci_high': round(r[5], 2)})
                if tag:
                    res0 = matched_min(A[ok], B, base)
                    if res0:
                        r0, _ = res0
                        rows.append({'loc': loc, 'A_te_status': te, 'A_places_total': len(A),
                                     'matched_on': 'location x CHG x reads x TE status', 'A_set': f'same A places as {label}',
                                     'A_places': r0[0], 'A_median': round(r0[1], 2), 'B_median': round(r0[2], 2),
                                     'A_minus_B': round(r0[3], 2), 'ci_low': round(r0[4], 2),
                                     'ci_high': round(r0[5], 2)})
            print(loc, te, 'done', flush=True)
    pd.DataFrame(rows).to_csv(a.out, sep='\t', index=False)
    print('done')


if __name__ == '__main__':
    main()
