#!/usr/bin/env python3
"""Loss of 24-nt reads in Pol IV-pathway mutant libraries, by genome copy class of the read sequence.

Each 24-nt read of a validation library (tag-count file SEQ<TAB>COUNT) is looked up in PREFIX.copies.npz of
copy_landscape.py (sequences of the annotation libraries with their perfect genome copies, and copies inside blocks and
inside Pol IV-dependent blocks). Classes:
  not in set   sequence absent from the annotation libraries (copy number unknown)
  0 copies     no perfect genome copy
  1, 2-20, >20 perfect copies; the last three are also split by 'has a copy in a Pol IV-dependent block' (dep) or not.
Reads are normalized with the miRNA size factor of compare/<group>.factors.tsv (sf_mirna); loss = 1 - mean(mutant) /
mean(wild type) over the libraries of the group.

Outputs: OUT.per_library.tsv (reads per class per library), OUT.loss.tsv (per group and class: wild-type share of 24-nt
reads, loss in the mutant)
"""
from __future__ import annotations

import argparse
import multiprocessing
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from block_sirnas import K, LUT  # noqa: E402

G = {}


def classes():
    return ['not in set', '0 copies', '1 dep', '1 other', '2-20 dep', '2-20 other', '>20 dep', '>20 other']


def count_library(path):
    t = pd.read_csv(path, sep='\t', header=None, names=['seq', 'n'], dtype={'seq': str, 'n': np.int64})
    t = t[t['seq'].str.len() == K]
    b = LUT[np.frombuffer(''.join(t['seq']).encode('ascii'), np.uint8).reshape(-1, K)]
    ok = (b < 4).all(axis=1)
    b, n = b[ok].astype(np.uint64), t['n'].to_numpy()[ok]
    code = np.zeros(len(b), np.uint64)
    for j in range(K):
        code = (code << np.uint64(2)) | b[:, j]
    codes = G['code']
    i = np.minimum(np.searchsorted(codes, code), len(codes) - 1)
    hit = codes[i] == code
    cop = np.where(hit, G['copies'][i], -1)
    dep = hit & (G['dep'][i] > 0)
    cls = np.select([~hit, cop == 0, (cop == 1) & dep, cop == 1, (cop <= 20) & dep, cop <= 20, dep],
                    [0, 1, 2, 3, 4, 5, 6], 7)
    return np.bincount(cls, weights=n, minlength=8)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--copies', required=True, help='PREFIX.copies.npz')
    ap.add_argument('--groups', required=True, help='groups.tsv (species, group, role, SRX)')
    ap.add_argument('--species', required=True)
    ap.add_argument('--core', nargs='+', required=True, help='groups to use')
    ap.add_argument('--compare-dir', required=True, help='folder with <group>.factors.tsv')
    ap.add_argument('--tag-dir', required=True, help='folder with <SRX>.tag')
    ap.add_argument('--out', required=True)
    ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()
    z = np.load(a.copies)
    G['code'], G['copies'], G['dep'] = z['code'], z['copies'], z['in_dep_blocks']
    gr = pd.read_csv(a.groups, sep='\t', header=None, names=['species', 'group', 'role', 'srx'])
    gr = gr[(gr['species'] == a.species) & gr['group'].isin(a.core)]
    libs = sorted(set(gr['srx']))
    paths = [os.path.join(a.tag_dir, f'{x}.tag') for x in libs]
    with ProcessPoolExecutor(a.workers, mp_context=multiprocessing.get_context('fork')) as ex:
        res = list(ex.map(count_library, paths))
    pl = pd.DataFrame(res, columns=classes(), index=libs)
    pl.to_csv(a.out + '.per_library.tsv', sep='\t')
    rows = []
    for g, x in gr.groupby('group'):
        f = pd.read_csv(os.path.join(a.compare_dir, f'{g}.factors.tsv'), sep='\t')
        f['srx'] = f['library'].str.rsplit('/', n=1).str[-1]
        sf = dict(zip(f['srx'], f['sf_mirna']))
        wt = [s for s in x.loc[x['role'] == 'wild_type', 'srx'] if s in sf]
        mu = [s for s in x.loc[x['role'] == 'mutant', 'srx'] if s in sf]
        if not wt or not mu:
            continue
        nw = pl.loc[wt].div([sf[s] for s in wt], axis=0).mean()
        nm = pl.loc[mu].div([sf[s] for s in mu], axis=0).mean()
        tot = pl.loc[wt].sum(axis=1)
        share = pl.loc[wt].div(tot, axis=0).mean()
        for c in classes():
            rows.append({'group': g, 'class': c, 'wt_share_%': round(100 * share[c], 2),
                         'loss_%': round(100 * (1 - nm[c] / nw[c]), 1) if nw[c] > 0 else np.nan})
        for name, cols in (('all 24-nt', classes()), ('>20 all', ['>20 dep', '>20 other']),
                           ('dep (any copies)', ['1 dep', '2-20 dep', '>20 dep'])):
            w_, m_ = nw[cols].sum(), nm[cols].sum()
            rows.append({'group': g, 'class': name, 'wt_share_%': round(100 * share[cols].sum(), 2),
                         'loss_%': round(100 * (1 - m_ / w_), 1) if w_ > 0 else np.nan})
    pd.DataFrame(rows).to_csv(a.out + '.loss.tsv', sep='\t', index=False)
    print('done')


if __name__ == '__main__':
    main()
