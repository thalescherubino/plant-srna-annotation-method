#!/usr/bin/env python3
"""Perfect genome copies of every 24-nt read sequence, and per-bin 24-nt read coverage by copy class.

Every distinct 24-nt sequence of the annotation libraries (condensed FASTA files, as in block_sirnas.py) is looked up at
every genome position on both strands (2-bit codes, binary search in the sorted sequence codes).

Pass 1 counts, per sequence, its perfect copies (genome positions on either strand), the copies whose midpoint lies in
a release block, and the copies in a Pol IV-dependent block.
Pass 2 sums, per --bin bp bin (by the 24-mer midpoint), the reads of each matching sequence divided by its copies
(proportional placement), split by copy class: 1 copy, 2-20 copies, more than 20 copies. It also counts the matched
24-mer positions per class, and the proportional reads of sequences with at least one copy in a Pol IV-dependent
block (any copy class).

Outputs (PREFIX = --out):
  PREFIX.copies.npz        per sequence, sorted by code: code, reads, copies, in_blocks, in_dep_blocks
  PREFIX.bins/<chrom>.npz  per bin: r1, r2, r3, rdep (proportional reads, float32), n1, n2, n3 (matched 24-mers)
  PREFIX.summary.txt

Usage: copy_landscape.py --genome G.fa --manifest library_manifest.tsv --condensed-dir DIR --blocks blocks.tsv
                         --out PREFIX [--bin 100] [--chunk 20000000] [--workers 16]
"""
from __future__ import annotations

import argparse
import multiprocessing
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from block_sirnas import K, LUT  # noqa: E402
from strict_targets import load_reads  # noqa: E402

G = {}   # globals shared with forked workers


def log(*m):
    print(time.strftime('%H:%M:%S'), *m, file=sys.stderr, flush=True)


def read_region(fa, row, start, end):
    """Bases [start, end) of one contig, via the .fai row (offset, line bases, line width)."""
    off, lb, lw = int(row['off']), int(row['lb']), int(row['lw'])
    a = off + (start // lb) * lw + start % lb
    b = off + (end // lb) * lw + end % lb
    with open(fa, 'rb') as f:
        f.seek(a)
        s = f.read(b - a)
    return s.replace(b'\n', b'').replace(b'\r', b'').upper()


def scan(chrom, start, end):
    """24-mers starting in [start, end): (positions, sequence index) of exact matches, + strand then - strand."""
    row = G['fai'].loc[chrom]
    stop = min(end + K - 1, int(row['len']))
    s = read_region(G['fa'], row, start, stop)
    b = LUT[np.frombuffer(s, np.uint8)]
    n = len(b) - K + 1
    if n <= 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    bad = np.concatenate([[0], np.cumsum(b > 3, dtype=np.int64)])
    valid = (bad[K:K + n] - bad[:n]) == 0
    del bad
    bb = np.where(b > 3, 0, b).astype(np.uint64)
    cc = np.uint64(3) - bb
    reads = G['codes']
    pos_out, idx_out = [], []
    for arr, js in ((bb, range(K)), (cc, range(K - 1, -1, -1))):
        q = np.zeros(n, np.uint64)
        for j in js:
            np.left_shift(q, np.uint64(2), out=q)
            np.bitwise_or(q, arr[j:j + n], out=q)
        order = np.argsort(q)                  # sorted needles: much faster binary search
        i = np.empty(n, np.int64)
        i[order] = np.searchsorted(reads, q[order])
        del order
        np.minimum(i, len(reads) - 1, out=i)
        m = valid & (reads[i] == q)
        p = np.nonzero(m)[0]
        pos_out.append(p + start)
        idx_out.append(i[p])
        del q, i, m
    return np.concatenate(pos_out), np.concatenate(idx_out)


def block_flags(chrom, pos):
    """0 outside blocks, 1 in a block, 2 in a Pol IV-dependent block (by the 24-mer midpoint)."""
    bl = G['blocks'].get(chrom)
    out = np.zeros(len(pos), np.int8)
    if bl is None or len(pos) == 0:
        return out
    st, en, dep = bl
    mid = pos + K // 2
    k = np.searchsorted(st, mid, side='right') - 1
    inb = (k >= 0) & (mid < en[np.maximum(k, 0)])
    out[inb] = 1
    out[inb & dep[np.maximum(k, 0)]] = 2
    return out


def pass1(task):
    chrom, start, end = task
    pos, idx = scan(chrom, start, end)
    fl = block_flags(chrom, pos)
    res = []
    for sel in (np.ones(len(idx), bool), fl >= 1, fl == 2):
        u, c = np.unique(idx[sel], return_counts=True)
        res.append((u, c.astype(np.int32)))
    return res


def pass2(task):
    chrom, start, end = task
    pos, idx = scan(chrom, start, end)
    b = G['bin']
    bins = (pos + K // 2) // b
    first = start // b
    last = (min(end + K, int(G['fai'].loc[chrom, 'len'])) + b - 1) // b
    nb = max(last - first, 1)
    rel = bins - first
    cop = G['copies'][idx]
    w = G['reads'][idx] / np.maximum(cop, 1)
    cls = np.where(cop == 1, 0, np.where(cop <= 20, 1, 2))
    out = {}
    for k, name in enumerate(('1', '2', '3')):
        sel = cls == k
        out['r' + name] = np.bincount(rel[sel], weights=w[sel], minlength=nb)[:nb].astype(np.float32)
        out['n' + name] = np.bincount(rel[sel], minlength=nb)[:nb].astype(np.int32)
    sel = G['depseq'][idx]
    out['rdep'] = np.bincount(rel[sel], weights=w[sel], minlength=nb)[:nb].astype(np.float32)
    return chrom, first, out


def init_blocks(path, fai):
    t = pd.read_csv(path, sep='\t', usecols=['chrom', 'start', 'end', 'mutant_label'], dtype={'chrom': str})
    out = {}
    for c, g in t.groupby('chrom'):
        g = g.sort_values('start')
        out[c] = ((g['start'].to_numpy() - 1).astype(np.int64), g['end'].to_numpy().astype(np.int64),
                  (g['mutant_label'] == 'dependent').to_numpy())
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genome', required=True)
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--condensed-dir', required=True)
    ap.add_argument('--blocks', required=True, help='release blocks TSV (chrom, 1-based start, end, mutant_label)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--bin', type=int, default=100)
    ap.add_argument('--chunk', type=int, default=20_000_000)
    ap.add_argument('--workers', type=int, default=16)
    a = ap.parse_args()
    fai = pd.read_csv(a.genome + '.fai', sep='\t', header=None, usecols=[0, 1, 2, 3, 4],
                      names=['name', 'len', 'off', 'lb', 'lw'], dtype={'name': str}).set_index('name')
    G['fa'], G['fai'], G['bin'] = a.genome, fai, a.bin
    G['blocks'] = init_blocks(a.blocks, fai)
    log('loading reads')
    codes, reads, nlib = load_reads(a.manifest, a.condensed_dir, min(a.workers, 8))
    G['codes'], G['reads'] = codes, reads.astype(np.float64)
    N = len(codes)
    log(f'{nlib} libraries, {N} distinct 24-nt sequences, {int(reads.sum())} reads')
    tasks = [(c, s, min(s + a.chunk, int(r['len']))) for c, r in fai.iterrows()
             for s in range(0, max(int(r['len']) - K + 1, 1), a.chunk)]
    log(f'{len(tasks)} chunks')
    copies = np.zeros(N, np.int32)
    inblk = np.zeros(N, np.int32)
    indep = np.zeros(N, np.int32)
    fork = multiprocessing.get_context('fork')
    with ProcessPoolExecutor(a.workers, mp_context=fork) as ex:
        for k, res in enumerate(ex.map(pass1, tasks)):
            for arr, (u, c) in zip((copies, inblk, indep), res):
                arr[u] += c
            if (k + 1) % 20 == 0:
                log(f'pass 1: {k + 1}/{len(tasks)}')
    np.savez(a.out + '.copies.npz', code=codes, reads=reads, copies=copies, in_blocks=inblk, in_dep_blocks=indep)
    log('pass 1 done')
    G['copies'], G['depseq'] = copies, indep > 0
    bdir = a.out + '.bins'
    os.makedirs(bdir, exist_ok=True)
    acc = {c: {k: np.zeros(-(-int(r['len']) // a.bin), np.float32 if k[0] == 'r' else np.int32)
               for k in ('r1', 'r2', 'r3', 'rdep', 'n1', 'n2', 'n3')} for c, r in fai.iterrows()}
    with ProcessPoolExecutor(a.workers, mp_context=fork) as ex:
        for k, (chrom, first, out) in enumerate(ex.map(pass2, tasks)):
            for key, v in out.items():
                tgt = acc[chrom][key]
                m = min(len(v), len(tgt) - first)
                tgt[first:first + m] += v[:m]
            if (k + 1) % 20 == 0:
                log(f'pass 2: {k + 1}/{len(tasks)}')
    for c, d in acc.items():
        np.savez(os.path.join(bdir, f'{c}.npz'), **d)
    log('pass 2 done')
    cls = np.select([copies == 0, copies == 1, copies <= 20], ['0 (no perfect copy)', '1', '2-20'], '>20')
    t = pd.DataFrame({'cls': cls, 'reads': reads, 'blk': inblk > 0, 'dep': indep > 0})
    s = t.groupby('cls').agg(sequences=('reads', 'size'), reads=('reads', 'sum'),
                             seq_with_copy_in_block=('blk', 'sum'), seq_with_copy_in_dep_block=('dep', 'sum'))
    s['reads_%'] = (100 * s['reads'] / s['reads'].sum()).round(2)
    s['reads_with_copy_in_block'] = t[t['blk']].groupby('cls')['reads'].sum()
    s['reads_with_copy_in_dep_block'] = t[t['dep']].groupby('cls')['reads'].sum()
    hc = copies[copies > 20]
    with open(a.out + '.summary.txt', 'w') as f:
        f.write(f'libraries {nlib}; distinct 24-nt sequences {N}; reads {int(reads.sum())}\n')
        f.write(s.to_string() + '\n')
        if len(hc):
            q = np.percentile(hc, [10, 25, 50, 75, 90, 99])
            f.write('copies of >20-copy sequences, percentiles 10/25/50/75/90/99: ' + ' '.join(f'{x:.0f}' for x in q)
                    + '\n')
        hcr = reads[copies > 20]
        f.write(f'>20-copy reads: share of their copies inside blocks (read-weighted mean): '
                f'{(hcr * inblk[copies > 20] / hc).sum() / max(hcr.sum(), 1):.4f}\n')
    log('done')


if __name__ == '__main__':
    main()
