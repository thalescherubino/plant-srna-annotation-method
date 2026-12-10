#!/usr/bin/env python3
"""Transposon annotation vs hc-siRNA target places and siRNA copy classes (EDTA-style TE GFF3, e.g. MaizeGDB B73 v5).

1. Coverage: union of transposon features (LTR, DNA/TIR, MITE, Helitron, LINE classes) and of all repeat features
   (adds knob, centromeric, rDNA spacer, subtelomeric, simple repeats), as a share of the assembly and of its non-N
   bases. Parent/part features (repeat_region, long_terminal_repeat, target_site_duplication) are skipped; the element
   feature spans them.
2. Each genome position gets its innermost feature (features painted longest first, so a nested insertion overrides
   the element it sits in). Family = Name attribute (EDTA library entry; '_LTR'/'_INT' suffixes removed), superfamily
   = Classification attribute.
3. Places (strict_targets.py windows): family/superfamily at the place midpoint, and the transposon-covered share of
   the place. Groups A-D and location (next/near/far from unmethylated DNA) as in gene_context.py.
   A vs B: PacBio CHH of A places compared with B places matched on location x CHG bin x perfect-match read quartile
   (as before), then also on superfamily, then also on family. All three are computed on the same A places (those
   with a family match), so the differences are comparable.
4. siRNA copy classes (copy_landscape.py bins): proportional reads of unique, 2-20 and >20-copy sequences, and of
   sequences with a copy in a Pol IV-dependent block, by superfamily of the bin midpoint; genome share per superfamily.

Outputs (PREFIX = --out): .coverage.tsv, .genome_superfamily.tsv, .windows_te.tsv.gz, .groups_te.tsv, .ab_te.tsv,
.ab_by_superfamily.tsv, .reads_superfamily.tsv, .reads_family_top.tsv
"""
from __future__ import annotations

import argparse
import os
import re
from collections import Counter

import numpy as np
import pandas as pd

PARTS = {'repeat_region', 'long_terminal_repeat', 'target_site_duplication'}
TE_CLASSES = ('LTR/', 'DNA/', 'MITE/', 'LINE/')


def log(msg):
    print(msg, flush=True)


def load_gff(path, rename):
    g = pd.read_csv(path, sep='\t', comment='#', header=None, usecols=[0, 2, 3, 4, 8],
                    names=['chrom', 'type', 's', 'e', 'attr'], dtype={'chrom': str})
    g = g[~g['type'].isin(PARTS)].copy()
    for r in rename:
        old, new = r.split(':', 1)
        g['chrom'] = np.where(g['chrom'].str.startswith(old), new + g['chrom'].str[len(old):], g['chrom'])
    g['s'] -= 1
    g['name'] = g['attr'].str.extract(r'Name=([^;]+)')[0].fillna('unknown').str.replace(r'_(LTR|INT)$', '', regex=True)
    g['cls'] = g['attr'].str.extract(r'Classification=([^;]+)')[0].fillna('unknown')
    g['is_te'] = g['cls'].str.startswith(TE_CLASSES)
    return g.drop(columns='attr').reset_index(drop=True)


def read_contig(fa, fai_row):
    off, ln, lb, lw = int(fai_row['off']), int(fai_row['len']), int(fai_row['lb']), int(fai_row['lw'])
    nbytes = (ln // lb) * lw + ln % lb
    with open(fa, 'rb') as f:
        f.seek(off)
        return f.read(nbytes).replace(b'\n', b'')[:ln]


def matched(t, pool, keys, col, rng, reps=20):
    """Median of t[col] vs median of pool members drawn with the same key (>= 5 members per key); bootstrap CI."""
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
    ap.add_argument('--te-gff', required=True)
    ap.add_argument('--genome', required=True, help='genome FASTA with .fai (contig names as in the windows)')
    ap.add_argument('--windows', required=True, help='strict_windows.tsv.gz of strict_targets.py')
    ap.add_argument('--bins', help='PREFIX.bins directory of copy_landscape.py (optional)')
    ap.add_argument('--bin', type=int, default=100)
    ap.add_argument('--rename', nargs='*', default=[])
    ap.add_argument('--out', required=True)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    fai = pd.read_csv(a.genome + '.fai', sep='\t', header=None, names=['chrom', 'len', 'off', 'lb', 'lw'],
                      dtype={'chrom': str}).set_index('chrom')
    g = load_gff(a.te_gff, a.rename)
    log(f'features {len(g)}; transposon features {int(g["is_te"].sum())}; contigs in GFF not in genome: '
        f'{sorted(set(g["chrom"]) - set(fai.index))[:5]}')
    cats = pd.Categorical(g['cls'])
    cls_names, cls_code = np.asarray(cats.categories), cats.codes.astype(np.int32)
    W = pd.read_csv(a.windows, sep='\t', dtype={'chrom': str})
    W = W.reset_index(drop=True)
    W['fam'], W['sup'], W['te_cov'] = 'none', 'none', 0.0

    cov_rows, comp = [], {}
    read_rows = []
    for c, row in fai.iterrows():
        L = int(row['len'])
        seq = read_contig(a.genome, row)
        nN = seq.count(b'N') + seq.count(b'n')
        x = g[g['chrom'] == c]
        te = x[x['is_te']]
        rep = np.zeros(L, bool)
        for s, e in zip(x['s'].to_numpy(), x['e'].to_numpy()):
            rep[s:e] = True
        inner = np.full(L, -1, np.int32)
        order = np.argsort(-(te['e'] - te['s']).to_numpy(), kind='stable')
        ts, tt, ti = te['s'].to_numpy()[order], te['e'].to_numpy()[order], te.index.to_numpy()[order]
        for s, e, i in zip(ts, tt, ti):
            inner[s:e] = i
        isn = np.frombuffer(seq, np.uint8)
        isn = (isn == ord('N')) | (isn == ord('n'))
        tem = inner >= 0
        cov_rows.append({'contig': c, 'length': L, 'N': nN, 'transposon_bp': int(tem.sum()),
                         'transposon_bp_nonN': int((tem & ~isn).sum()), 'all_repeat_bp': int((rep | tem).sum()),
                         'all_repeat_bp_nonN': int(((rep | tem) & ~isn).sum())})
        lab = np.where(inner >= 0, cls_code[np.maximum(inner, 0)], -1)
        cnt = np.bincount(lab[~isn] + 1, minlength=len(cls_names) + 1)
        for v, n in zip(['none'] + list(cls_names), cnt):
            comp[v] = comp.get(v, 0) + int(n)
        del lab
        # places
        sel = np.flatnonzero((W['chrom'] == c).to_numpy())
        if len(sel):
            s, e = W.loc[sel, 'start'].to_numpy(), W.loc[sel, 'end'].to_numpy()
            mid = np.minimum((s + e) // 2, L - 1)
            k = inner[mid]
            cs = np.concatenate([[0], np.cumsum(tem, dtype=np.int64)])
            W.loc[sel, 'te_cov'] = (cs[np.minimum(e, L)] - cs[s]) / np.maximum(e - s, 1)
            W.loc[sel, 'fam'] = np.where(k >= 0, g['name'].to_numpy()[np.maximum(k, 0)], 'none')
            W.loc[sel, 'sup'] = np.where(k >= 0, g['cls'].to_numpy()[np.maximum(k, 0)], 'none')
        # bins
        if a.bins and os.path.exists(os.path.join(a.bins, f'{c}.npz')):
            D = np.load(os.path.join(a.bins, f'{c}.npz'))
            nb = len(D['r1'])
            mid = np.minimum(np.arange(nb) * a.bin + a.bin // 2, L - 1)
            k = inner[mid]
            hc_only = (D['n3'] > 0) & (D['n1'] == 0) & (D['n2'] == 0)
            df = pd.DataFrame({'sup': np.where(k >= 0, g['cls'].to_numpy()[np.maximum(k, 0)], 'none'),
                               'fam': np.where(k >= 0, g['name'].to_numpy()[np.maximum(k, 0)], 'none'),
                               'r1': D['r1'], 'r2': D['r2'], 'r3': D['r3'], 'rdep': D['rdep'],
                               'hc_only_bins': hc_only.astype(int), 'bins': 1})
            read_rows.append(df.groupby(['sup', 'fam']).sum())
        log(f'{c} done')

    cov = pd.DataFrame(cov_rows)
    tot = cov.drop(columns='contig').sum()
    chrom = cov[cov['contig'].str.fullmatch(r'(chr)?\d+')].drop(columns='contig').sum()
    out = []
    for name, t in (('all contigs', tot), ('numbered chromosomes', chrom)):
        out.append({'set': name, 'length_bp': int(t['length']), 'N_bp': int(t['N']),
                    'transposon_%_of_assembly': round(100 * t['transposon_bp'] / t['length'], 2),
                    'transposon_%_of_nonN': round(100 * t['transposon_bp_nonN'] / (t['length'] - t['N']), 2),
                    'all_repeats_%_of_assembly': round(100 * t['all_repeat_bp'] / t['length'], 2),
                    'all_repeats_%_of_nonN': round(100 * t['all_repeat_bp_nonN'] / (t['length'] - t['N']), 2)})
    pd.DataFrame(out).to_csv(a.out + '.coverage.tsv', sep='\t', index=False)
    cov.to_csv(a.out + '.coverage_by_contig.tsv', sep='\t', index=False)
    cs = pd.Series(comp).sort_values(ascending=False)
    pd.DataFrame({'superfamily': cs.index, 'bp_nonN': cs.values,
                  'share_%': (100 * cs / cs.sum()).round(2).values}).to_csv(a.out + '.genome_superfamily.tsv',
                                                                              sep='\t', index=False)
    log(pd.DataFrame(out).to_string())

    # places
    tg = W['set'] == 'target'
    ex, un = W['exact24_pos'] > 0, W['clear_n'] > 0
    W['group'] = np.select([~tg, ex & un, ex & ~un, ~ex & un], ['random', 'A', 'B', 'C'], 'D')
    W['loc'] = np.select([W['dist'] <= 0, W['dist'] <= 1000], ['next', 'near'], 'far')
    W[['set', 'chrom', 'start', 'end', 'group', 'loc', 'fam', 'sup', 'te_cov']].to_csv(
        a.out + '.windows_te.tsv.gz', sep='\t', index=False)
    rows = []
    for gname in ('A', 'B', 'C', 'D', 'random'):
        x = W[W['group'] == gname]
        for loc in ('next', 'near', 'far', 'all'):
            y = x if loc == 'all' else x[x['loc'] == loc]
            r = {'group': gname, 'loc': loc, 'places': len(y),
                 'in_transposon_%': round(100 * (y['sup'] != 'none').mean(), 1) if len(y) else np.nan,
                 'median_te_cov_%': round(100 * y['te_cov'].median(), 1) if len(y) else np.nan}
            for sname, share in (y['sup'].value_counts(normalize=True) * 100).round(1).head(6).items():
                r[f'top_{sname}'] = share
            rows.append(r)
    pd.DataFrame(rows).to_csv(a.out + '.groups_te.tsv', sep='\t', index=False)

    P = W[tg].copy()
    P['chgbin'] = np.minimum((P['CHG'].fillna(-1) * 10).astype(int), 9)
    E = P['group'].isin(['A', 'B'])
    P['eq'] = -1
    P.loc[E, 'eq'] = pd.qcut(P.loc[E, 'exact24_reads'].rank(method='first'), 4, labels=False).astype(int)
    base = ['loc', 'chgbin', 'eq']
    rows = []
    for loc in ('next', 'near', 'far', 'all'):
        sel = (P['loc'] == loc) if loc != 'all' else np.ones(len(P), bool)
        A = P[sel & (P['group'] == 'A') & P['CHG'].notna() & P['CHH'].notna()]
        B = P[sel & (P['group'] == 'B') & P['CHG'].notna() & P['CHH'].notna()]
        # A places that have >= 5 B places with the same family key
        n = Counter(map(tuple, B[base + ['fam']].itertuples(index=False)))
        keep = np.array([n[k] >= 5 for k in map(tuple, A[base + ['fam']].itertuples(index=False))], bool)
        for subset, AA in (('all A places', A), ('A places with a family match', A[keep])):
            for label, keys in (('location x CHG x reads', base), ('+ superfamily', base + ['sup']),
                                ('+ family', base + ['fam'])):
                if subset == 'all A places' and label != 'location x CHG x reads':
                    continue
                r = matched(AA, B, keys, 'CHH', rng)
                if r:
                    rows.append({'loc': loc, 'A_set': subset, 'matched_on': label, 'A_places': r[0],
                                 'A_in_transposon_%': round(100 * (AA['sup'] != 'none').mean(), 1),
                                 'A_median': round(r[1], 2), 'B_median': round(r[2], 2), 'A_minus_B': round(r[3], 2),
                                 'ci_low': round(r[4], 2), 'ci_high': round(r[5], 2)})
        log(f'A vs B {loc} done')
    pd.DataFrame(rows).to_csv(a.out + '.ab_te.tsv', sep='\t', index=False)

    rows = []
    for loc in ('next', 'all'):
        sel = (P['loc'] == loc) if loc != 'all' else np.ones(len(P), bool)
        for sname in P.loc[sel & (P['group'] == 'A'), 'sup'].value_counts().index[:12]:
            A = P[sel & (P['group'] == 'A') & (P['sup'] == sname) & P['CHG'].notna()]
            B = P[sel & (P['group'] == 'B') & (P['sup'] == sname) & P['CHG'].notna()]
            r = matched(A, B, base + ['fam'], 'CHH', rng)
            if r:
                rows.append({'loc': loc, 'superfamily': sname, 'A_places': r[0], 'A_median': round(r[1], 2),
                             'B_median': round(r[2], 2), 'A_minus_B': round(r[3], 2), 'ci_low': round(r[4], 2),
                             'ci_high': round(r[5], 2)})
    pd.DataFrame(rows).to_csv(a.out + '.ab_by_superfamily.tsv', sep='\t', index=False)

    if read_rows:
        R = pd.concat(read_rows).groupby(level=[0, 1]).sum()
        S = R.groupby(level=0).sum()
        T = S.sum()
        o = pd.DataFrame({'genome_bins_%': 100 * S['bins'] / T['bins'],
                          'unique_reads_%': 100 * S['r1'] / T['r1'], '2-20_reads_%': 100 * S['r2'] / T['r2'],
                          'high_copy_reads_%': 100 * S['r3'] / T['r3'],
                          'reads_with_dep_block_copy_%': 100 * S['rdep'] / T['rdep'],
                          'high_copy_only_bins_%': 100 * S['hc_only_bins'] / T['hc_only_bins']}).round(2)
        o.sort_values('high_copy_reads_%', ascending=False).to_csv(a.out + '.reads_superfamily.tsv', sep='\t')
        F = R.reset_index()
        F = F[F['fam'] != 'none']
        F['family_group'] = F['fam'].map(lambda s: s if re.match(r'^(TE_\d+|chr\w*_\d+)$', s) else s.split('_')[0])
        F = F.groupby(['family_group', 'sup'])[['r1', 'r2', 'r3', 'rdep', 'bins']].sum().reset_index()
        F['high_copy_reads_%'] = (100 * F['r3'] / T['r3']).round(2)
        F['unique_reads_%'] = (100 * F['r1'] / T['r1']).round(2)
        F['genome_bins_%'] = (100 * F['bins'] / T['bins']).round(2)
        F.sort_values('r3', ascending=False).head(30)[['family_group', 'sup', 'high_copy_reads_%', 'unique_reads_%',
                                                       'genome_bins_%']].to_csv(a.out + '.reads_family_top.tsv',
                                                                                sep='\t', index=False)
    log('done')


if __name__ == '__main__':
    main()
