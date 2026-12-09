#!/usr/bin/env python3
"""Genome matches of block siRNAs with up to 2 mismatches (methylation sprint, task 4, step 2).

bowtie -f -v 2 -k CAP+1 --best lists every match with 0, 1 or 2 mismatches, up to CAP+1 per siRNA. siRNAs with more
than CAP matches are flagged `capped`; their sites are not listed. Each match (a 24-nt site) is classed by its midpoint:
  cis    inside one of the siRNA's own blocks (PREFIX.sirna_blocks.tsv.gz of block_sirnas.py)
  block  inside another block
  c24    inside a 24-nt ShortStack cluster (DicerCall 24 in any Results.txt given) but outside every block
  other  inside another ShortStack cluster (DicerCall 21, 22, 23 or N)
  none   outside every cluster
Outputs (PREFIX = --out):
  PREFIX.per_sirna.tsv.gz  sid, reads, n_matches, capped, matches with 0/1/2 mismatches, matches per location class
  PREFIX.sites.npz         one entry per non-cis site of the uncapped siRNAs (strands pooled): contigs (names), contig
                           (index into contigs), start (0-based; site = start..start+24), cls (index into CLASSES),
                           min_mm, n_sirnas, reads (sum of the reads of the matching siRNAs), reads_shared (the same,
                           each siRNA's reads divided by its number of matches)
  PREFIX.summary.txt
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

K = 24
CLASSES = np.array(['cis', 'block', 'c24', 'other', 'none'])


def by_contig(names):
    """[(contig, row indices)] for an array of contig names."""
    codes, uniq = pd.factorize(names)
    order = np.argsort(codes, kind='stable')
    bounds = np.searchsorted(codes[order], np.arange(len(uniq) + 1))
    return [(c, order[bounds[i]:bounds[i + 1]]) for i, c in enumerate(uniq)]


def merged(df):
    """{contig: (starts, ends)} of merged 0-based half-open intervals."""
    out = {}
    for c, g in df.groupby('chrom', sort=False):
        g = g.sort_values('start')
        s, e = g['start'].to_numpy(np.int64), g['end'].to_numpy(np.int64)
        new = np.r_[True, s[1:] > np.maximum.accumulate(e)[:-1]]
        first = np.flatnonzero(new)
        out[c] = (s[first], np.maximum.reduceat(e, first))
    return out


def locate(iv, groups, pos):
    """Index (or id, if iv holds a third array) of the interval holding each position; -1 if none."""
    res = np.full(len(pos), -1, np.int64)
    for c, rows in groups:
        if c not in iv:
            continue
        s, e = iv[c][0], iv[c][1]
        p = pos[rows]
        k = np.searchsorted(s, p, side='right') - 1
        ok = (k >= 0) & (p < e[np.maximum(k, 0)])
        res[rows[ok]] = iv[c][2][k[ok]] if len(iv[c]) > 2 else k[ok]
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--step1', required=True, help='PREFIX of block_sirnas.py')
    ap.add_argument('--blocks', required=True, help='blocks BED (the one given to block_sirnas.py)')
    ap.add_argument('--results', nargs='+', required=True, help='ShortStack Results.txt files (both placement modes)')
    ap.add_argument('--index', required=True, help='bowtie 1 index prefix of the genome')
    ap.add_argument('--out', required=True)
    ap.add_argument('--cap', type=int, default=100)
    ap.add_argument('--threads', type=int, default=16)
    ap.add_argument('--bowtie', default='bowtie')
    ap.add_argument('--keep-hits', action='store_true', help='keep PREFIX.hits.tsv')
    ap.add_argument('--reuse-hits', action='store_true', help='parse an existing PREFIX.hits.tsv instead of aligning')
    a = ap.parse_args()
    log = lambda m: print(m, file=sys.stderr, flush=True)

    tab = pd.read_csv(a.step1 + '.sirnas.tsv.gz', sep='\t', usecols=['sid', 'reads'])
    sids = tab['sid'].to_numpy(np.int64)
    reads = tab['reads'].to_numpy(np.int64)
    n = len(sids)
    rank = np.full(sids.max() + 1, -1, np.int64)
    rank[sids] = np.arange(n)

    b = pd.read_csv(a.blocks, sep='\t', header=None, usecols=[0, 1, 2, 3], names=['chrom', 'start', 'end', 'name'],
                    dtype={'chrom': str, 'name': str})
    nb = len(b)
    biv = {}
    for c, g in b.groupby('chrom', sort=False):
        g = g.sort_values('start')
        biv[c] = (g['start'].to_numpy(np.int64), g['end'].to_numpy(np.int64), g.index.to_numpy(np.int64))
    pairs = pd.read_csv(a.step1 + '.sirna_blocks.tsv.gz', sep='\t', dtype={'sid': np.int64, 'block': str})
    bidx = pd.Series(np.arange(nb), index=b['name'].to_numpy())
    cis_keys = np.unique(rank[pairs['sid'].to_numpy()] * nb + pairs['block'].map(bidx).to_numpy(np.int64))
    res = []
    for p in a.results:
        r = pd.read_csv(p, sep='\t', usecols=['Chrom', 'Start', 'End', 'DicerCall'],
                        dtype={'Chrom': str, 'DicerCall': str})
        res.append(pd.DataFrame({'chrom': r['Chrom'], 'start': r['Start'].astype(np.int64) - 1,
                                 'end': r['End'].astype(np.int64), 'dicer': r['DicerCall']}))
    res = pd.concat(res, ignore_index=True)
    c24 = merged(res[res['dicer'] == '24'])
    oth = merged(res[res['dicer'] != '24'])

    hits = a.out + '.hits.tsv'
    if not (a.reuse_hits and os.path.exists(hits)):
        cmd = [a.bowtie, '-f', '-v', '2', '-k', str(a.cap + 1), '--best', '-p', str(a.threads), '--suppress', '5,6,7',
               a.index, a.step1 + '.sirnas.fa']
        log('aligning: ' + ' '.join(cmd))
        with open(hits + '.tmp', 'wb') as fh:
            r = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE)
        if r.returncode != 0:
            raise RuntimeError(r.stderr.decode())
        os.replace(hits + '.tmp', hits)
        log(r.stderr.decode().strip())

    nc = len(CLASSES)
    nmatch = np.zeros(n, np.int64)
    per_mm = np.zeros(n * 3, np.int64)
    per_cls = np.zeros(n * nc, np.int64)
    contigs, parts = {}, []
    for ch in pd.read_csv(hits, sep='\t', header=None, names=['sid', 'strand', 'chrom', 'pos', 'mm'],
                          usecols=['sid', 'chrom', 'pos', 'mm'], na_filter=False, chunksize=20_000_000,
                          dtype={'sid': np.int64, 'chrom': str, 'pos': np.int64, 'mm': str}):
        s = rank[ch['sid'].to_numpy()]
        mm = ch['mm'].str.count('>').to_numpy(np.int64)       # descriptors look like 7:A>G,15:C>T
        pos = ch['pos'].to_numpy(np.int64)
        groups = by_contig(ch['chrom'])
        mid = pos + K // 2
        blk = locate(biv, groups, mid)
        cls = np.full(len(s), 4, np.int8)
        cls[locate(oth, groups, mid) >= 0] = 3
        cls[locate(c24, groups, mid) >= 0] = 2
        inb = np.flatnonzero(blk >= 0)
        cls[inb] = 1
        key = s[inb] * nb + blk[inb]
        j = np.minimum(np.searchsorted(cis_keys, key), len(cis_keys) - 1)
        cls[inb[cis_keys[j] == key]] = 0
        nmatch += np.bincount(s, minlength=n)
        per_mm += np.bincount(s * 3 + mm, minlength=n * 3)
        per_cls += np.bincount(s * nc + cls, minlength=n * nc)
        code = np.empty(len(s), np.int64)
        for c, rows in groups:
            code[rows] = contigs.setdefault(c, len(contigs))
        k = cls > 0
        parts.append(pd.DataFrame({'key': (code[k] << 32) | pos[k], 'sid': s[k], 'cls': cls[k], 'mm': mm[k]})
                     .drop_duplicates(['key', 'sid']))       # a site matched on both strands counts once
        log(f'parsed {nmatch.sum()} matches')

    capped = nmatch > a.cap
    st = pd.concat(parts, ignore_index=True)
    del parts
    st = st[~capped[st['sid'].to_numpy()]]
    sid = st['sid'].to_numpy()
    st['reads'] = reads[sid]
    st['reads_shared'] = reads[sid] / nmatch[sid]
    g = st.groupby('key', sort=True).agg(cls=('cls', 'min'), min_mm=('mm', 'min'), n_sirnas=('sid', 'count'),
                                         reads=('reads', 'sum'), reads_shared=('reads_shared', 'sum'))
    del st
    keys = g.index.to_numpy(np.int64)
    names = np.array(sorted(contigs, key=contigs.get), dtype=str)
    np.savez(a.out + '.sites.npz', contigs=names, contig=(keys >> 32).astype(np.int32),
             start=keys & 0xFFFFFFFF, cls=g['cls'].to_numpy(np.int8), min_mm=g['min_mm'].to_numpy(np.int8),
             n_sirnas=g['n_sirnas'].to_numpy(np.int32), reads=g['reads'].to_numpy(np.int64),
             reads_shared=g['reads_shared'].to_numpy(np.float64))

    ps = pd.DataFrame({'sid': sids, 'reads': reads, 'n_matches': nmatch, 'capped': capped.astype(np.int8)})
    pm, pc = per_mm.reshape(n, 3), per_cls.reshape(n, nc)
    for j in range(3):
        ps[f'mm{j}'] = pm[:, j]
    for j, c in enumerate(CLASSES):
        ps[c] = pc[:, j]
    ps.to_csv(a.out + '.per_sirna.tsv.gz', sep='\t', index=False)

    u = ~capped
    with open(a.out + '.summary.txt', 'w') as f:
        print(f'block siRNAs {n}; no match {(nmatch == 0).sum()}; > {a.cap} matches (capped, sites not listed) '
              f'{capped.sum()} ({reads[capped].sum()} of {reads.sum()} reads)', file=f)
        print(f'matches of uncapped siRNAs: {nmatch[u].sum()}; by mismatches ' +
              ', '.join(f'{j} mm {pm[u, j].sum()}' for j in range(3)) + '; by location ' +
              ', '.join(f'{c} {pc[u, j].sum()}' for j, c in enumerate(CLASSES)), file=f)
        print(f'uncapped siRNAs with >= 1 match outside their own blocks: {(pc[u, 1:].sum(1) > 0).sum()}; outside every '
              f'cluster: {(pc[u, 4] > 0).sum()}; median matches per uncapped siRNA {np.median(nmatch[u]):.0f}', file=f)
        for j, c in enumerate(CLASSES[1:], 1):
            h = g[g['cls'] == j]
            print(f'sites {c}: {len(h)} (best match with 0/1/2 mm: ' +
                  '/'.join(str((h['min_mm'] == m).sum()) for m in range(3)) +
                  f'); median siRNAs per site {h["n_sirnas"].median():.0f}, median reads {h["reads"].median():.0f}',
                  file=f)
    if not a.keep_hits:
        os.remove(hits)
    log(open(a.out + '.summary.txt').read())


if __name__ == '__main__':
    main()
