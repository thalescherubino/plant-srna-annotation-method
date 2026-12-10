#!/usr/bin/env python3
"""Collect the 24-nt siRNAs of hc-siRNA blocks, per library (methylation sprint, task 4, step 1).

Every distinct 24-nt sequence of the annotation libraries is aligned once to the genome with the rule used for the loci:
bowtie -v 1 -k 21 --best --strata (best stratum, at most 1 mismatch). Sequences with more than 20 best hits are dropped
here. ShortStack 4 does not drop them: it keeps 20 of their alignments (tag XY:Z:H) and places each read on one of
those 20 by its --mmap rule, so they count toward its clusters. copy_landscape.py and class_loss.py cover the
high-copy sequences. A sequence is a *block siRNA* if the midpoint of one of its best hits lies inside a block.
Production of a block in a library = sum over its siRNAs of (reads of the siRNA in the library) / (number of best hits
of the siRNA), i.e. proportional placement over the best hits.

Input libraries: ShortStack condensed FASTA files (`>LIB_Cd<i>_<count>` then the sequence), one per library, named
<library_id>.fa.gz in --condensed-dir; organ per library from the `organ` column of --manifest.

Outputs (PREFIX = --out):
  PREFIX.sirnas.tsv.gz       one row per block siRNA: sid, seq, reads, n_libraries, organs, n_best_hits, best_mm, n_blocks
  PREFIX.sirna_blocks.tsv.gz the blocks of each block siRNA (sid, block), one row per pair
  PREFIX.sirnas.fa           the block siRNAs (>sid), input of sirna_targets.py
  PREFIX.production.tsv.gz   per block: siRNAs, reads (proportional), libraries and organs with reads, then one column
                             per library
  PREFIX.libraries.tsv       per library: organ, 24-nt reads, mapped (1-20 best hits), in blocks (proportional)
  PREFIX.summary.txt
"""
from __future__ import annotations

import argparse
import gzip
import os
import subprocess
import sys
import threading
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy import sparse

K = 24
MAX_HITS = 20
LUT = np.full(256, 255, np.uint8)
for _i, _b in enumerate(b'ACGT'):
    LUT[_b] = _i
BASES = np.frombuffer(b'ACGT', np.uint8)


def encode(seqs: list[str]) -> np.ndarray:
    """24-nt ACGT strings -> uint64 codes (2 bits per base). Callers pass ACGT-only sequences."""
    b = LUT[np.frombuffer(''.join(seqs).encode('ascii'), np.uint8).reshape(-1, K)].astype(np.uint64)
    code = np.zeros(len(b), np.uint64)
    for j in range(K):
        code = (code << np.uint64(2)) | b[:, j]
    return code


def decode(codes: np.ndarray) -> np.ndarray:
    out = np.empty((len(codes), K), np.uint8)
    c = codes.copy()
    for j in range(K - 1, -1, -1):
        out[:, j] = BASES[(c & np.uint64(3)).astype(np.int64)]
        c >>= np.uint64(2)
    return out.view(f'S{K}').ravel()


def read_library(path: str):
    """24-nt ACGT sequences of one condensed FASTA -> (codes, counts)."""
    with gzip.open(path, 'rt') as f:
        lines = f.read().split('\n')
    heads, seqs = lines[0::2], lines[1::2]
    n = min(len(heads), len(seqs))
    keep = [i for i in range(n) if len(seqs[i]) == K and heads[i].startswith('>')]
    if not keep:
        return np.zeros(0, np.uint64), np.zeros(0, np.int64)
    c = np.array([int(heads[i].rsplit('_', 1)[1]) for i in keep], dtype=np.int64)
    b = LUT[np.frombuffer(''.join(seqs[i] for i in keep).encode('ascii'), np.uint8).reshape(-1, K)]
    ok = (b < 4).all(axis=1)                    # ACGT only
    b = b[ok].astype(np.uint64)
    code = np.zeros(len(b), np.uint64)
    for j in range(K):
        code = (code << np.uint64(2)) | b[:, j]
    return code, c[ok]


def load_blocks(path: str):
    """BED (0-based) -> {chrom: (starts, ends, block indices)}, block names."""
    b = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2, 3], names=['chrom', 'start', 'end', 'name'],
                    dtype={'chrom': str})
    b = b.reset_index(drop=True)
    out = {}
    for chrom, g in b.groupby('chrom', sort=False):
        g = g.sort_values('start')
        s, e = g['start'].to_numpy(np.int64), g['end'].to_numpy(np.int64)
        if np.any(s[1:] < e[:-1]):
            raise ValueError(f'{path}: overlapping blocks on {chrom}')
        out[chrom] = (s, e, g.index.to_numpy(np.int64))
    return out, b['name'].to_numpy()


def in_blocks(blocks, chrom: np.ndarray, mid: np.ndarray) -> np.ndarray:
    """Block index of each midpoint (-1 if outside every block)."""
    res = np.full(len(mid), -1, np.int64)
    codes, uniq = pd.factorize(chrom)                 # one sort instead of one full scan per contig (many scaffolds)
    order = np.argsort(codes, kind='stable')
    bounds = np.searchsorted(codes[order], np.arange(len(uniq) + 1))
    for i, c in enumerate(uniq):
        if c not in blocks:
            continue
        s, e, idx = blocks[c]
        rows = order[bounds[i]:bounds[i + 1]]
        k = np.searchsorted(s, mid[rows], side='right') - 1
        ok = (k >= 0) & (mid[rows] < e[np.maximum(k, 0)])
        res[rows[ok]] = idx[k[ok]]
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--manifest', required=True, help='library manifest TSV with library_id and organ columns')
    ap.add_argument('--condensed-dir', required=True, help='folder with <library_id>.fa.gz condensed FASTA files')
    ap.add_argument('--blocks', required=True, help='hc-siRNA blocks, BED (0-based, non-overlapping)')
    ap.add_argument('--index', required=True, help='bowtie 1 index prefix of the genome')
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=16)
    ap.add_argument('--bowtie', default='bowtie')
    ap.add_argument('--keep-hits', action='store_true', help='keep the raw bowtie output (PREFIX.hits.tsv)')
    a = ap.parse_args()
    log = lambda m: print(m, file=sys.stderr, flush=True)

    man = pd.read_csv(a.manifest, sep='\t', dtype=str)
    libs = man['library_id'].tolist()
    organ_of = man['organ'].tolist()
    organs = sorted(set(organ_of))
    if len(organs) > 62:
        raise ValueError('too many organs for the bit mask')
    organ_bit = np.array([1 << organs.index(o) for o in organ_of], dtype=np.int64)
    paths = [os.path.join(a.condensed_dir, f'{lib}.fa.gz') for lib in libs]
    missing = [p for p in paths if not os.path.exists(p)]
    if missing:
        raise FileNotFoundError(f'{len(missing)} condensed files missing, e.g. {missing[:2]}')

    # ---- 1. distinct 24-nt sequences over all libraries, with per-library counts (sparse)
    log(f'reading {len(libs)} libraries')
    with ProcessPoolExecutor(max_workers=min(a.threads, 16)) as ex:
        parts = list(ex.map(read_library, paths))
    codes = np.concatenate([p[0] for p in parts])
    counts = np.concatenate([p[1] for p in parts])
    lib_ix = np.concatenate([np.full(len(p[0]), k, np.int64) for k, p in enumerate(parts)])
    del parts
    uniq, inv = np.unique(codes, return_inverse=True)
    del codes
    n_seq = len(uniq)
    S = sparse.csr_matrix((counts.astype(np.float64), (inv, lib_ix)), shape=(n_seq, len(libs)))
    reads_seq = np.asarray(S.sum(axis=1)).ravel()
    nlib_seq = np.diff(S.indptr)
    organ_mask = np.zeros(n_seq, np.int64)
    np.bitwise_or.at(organ_mask, inv, organ_bit[lib_ix])
    del inv, lib_ix, counts
    log(f'{n_seq} distinct 24-nt sequences, {reads_seq.sum():.0f} reads')

    # ---- 2. align every distinct sequence once (loci rule), raw hits to a file
    hits_path = a.out + '.hits.tsv'
    seq_bytes = decode(uniq)
    cmd = [a.bowtie, '-f', '-v', '1', '-k', str(MAX_HITS + 1), '--best', '--strata', '-p', str(a.threads),
           '--suppress', '5,6,7', a.index, '-']
    log('aligning: ' + ' '.join(cmd))
    with open(hits_path, 'wb') as out:
        p = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=out, stderr=subprocess.PIPE)

        def feed():
            step = 1_000_000
            for i in range(0, n_seq, step):
                chunk = seq_bytes[i:i + step]
                ids = np.arange(i, i + len(chunk))
                p.stdin.write(b''.join(b'>%d\n%s\n' % (j, s) for j, s in zip(ids.tolist(), chunk.tolist())))
            p.stdin.close()

        t = threading.Thread(target=feed)
        t.start()
        err = p.stderr.read().decode()
        t.join()
        if p.wait() != 0:
            raise RuntimeError(f'bowtie failed: {err}')
    log(err.strip())

    # ---- 3. parse hits: number of best hits per sequence, best mismatch count, block of each hit
    blocks, block_names = load_blocks(a.blocks)
    n_blocks = len(block_names)
    nhits = np.zeros(n_seq, np.int64)
    best_mm = np.full(n_seq, -1, np.int8)
    pair_sid, pair_blk = [], []
    for ch in pd.read_csv(hits_path, sep='\t', header=None, names=['sid', 'strand', 'chrom', 'pos', 'mm'],
                          dtype={'sid': np.int64, 'strand': str, 'chrom': str, 'pos': np.int64, 'mm': str},
                          keep_default_na=False, chunksize=20_000_000):
        sid = ch['sid'].to_numpy()
        nhits += np.bincount(sid, minlength=n_seq)
        mms = ch['mm'].fillna('').astype(str)
        mm = np.where(mms.to_numpy() == '', 0, mms.str.count(',').to_numpy() + 1).astype(np.int8)
        best_mm[sid] = mm                      # one stratum per sequence (--best --strata)
        blk = in_blocks(blocks, ch['chrom'].to_numpy(), ch['pos'].to_numpy() + K // 2)
        m = blk >= 0
        pair_sid.append(sid[m])
        pair_blk.append(blk[m])
    if not a.keep_hits:
        os.remove(hits_path)
    pair_sid, pair_blk = np.concatenate(pair_sid), np.concatenate(pair_blk)
    usable = (nhits >= 1) & (nhits <= MAX_HITS)
    keep = usable[pair_sid]
    pair_sid, pair_blk = pair_sid[keep], pair_blk[keep]
    log(f'mapped (1-{MAX_HITS} best hits): {usable.sum()} sequences; dropped > {MAX_HITS} hits: {(nhits > MAX_HITS).sum()}; '
        f'hits inside blocks: {len(pair_sid)}')

    # ---- 4. production per block and library (proportional placement)
    w = 1.0 / nhits[pair_sid]
    H = sparse.csr_matrix((w, (pair_blk, pair_sid)), shape=(n_blocks, n_seq))
    P = (H @ S).toarray()                                       # blocks x libraries
    blk_sirna = sparse.csr_matrix((np.ones(len(pair_sid)), (pair_blk, pair_sid)), shape=(n_blocks, n_seq))
    blk_sirna.sum_duplicates()
    n_sirnas_blk = np.diff(blk_sirna.indptr)
    libs_with = (P > 0).sum(axis=1)
    organ_names = np.array(organs)
    blk_organs = [';'.join(sorted(set(organ_names[[organs.index(organ_of[j]) for j in np.flatnonzero(P[i] > 0)]])))
                  for i in range(n_blocks)]
    prod = pd.DataFrame({'block': block_names, 'n_sirnas': n_sirnas_blk, 'reads': P.sum(axis=1).round(3),
                         'n_libraries': libs_with,
                         'n_organs': [len(x.split(';')) if x else 0 for x in blk_organs], 'organs': blk_organs})
    prod = pd.concat([prod, pd.DataFrame(P.round(3), columns=libs)], axis=1)
    prod.to_csv(a.out + '.production.tsv.gz', sep='\t', index=False)

    # ---- 5. block siRNAs
    bs = np.unique(pair_sid)
    pairs = pd.DataFrame({'sid': pair_sid, 'block': block_names[pair_blk]}).drop_duplicates().sort_values(['sid', 'block'])
    pairs.to_csv(a.out + '.sirna_blocks.tsv.gz', sep='\t', index=False)
    mask_names = {m: ';'.join(organ_names[[k for k in range(len(organs)) if m >> k & 1]]) for m in np.unique(organ_mask[bs])}
    nb = pairs.groupby('sid').size()
    tab = pd.DataFrame({'sid': bs, 'seq': seq_bytes[bs].astype(str), 'reads': reads_seq[bs].round(0).astype(np.int64),
                        'n_libraries': nlib_seq[bs], 'organs': [mask_names[m] for m in organ_mask[bs]],
                        'n_best_hits': nhits[bs], 'best_mm': best_mm[bs], 'n_blocks': nb.reindex(bs).to_numpy()})
    tab.to_csv(a.out + '.sirnas.tsv.gz', sep='\t', index=False)
    with open(a.out + '.sirnas.fa', 'w') as f:
        for sid, seq in zip(tab['sid'].tolist(), tab['seq'].tolist()):
            f.write(f'>{sid}\n{seq}\n')

    # ---- 6. per-library and overall summaries
    mapped_lib = np.asarray(S[usable].sum(axis=0)).ravel()
    total_lib = np.asarray(S.sum(axis=0)).ravel()
    inblk_lib = P.sum(axis=0)
    lt = pd.DataFrame({'library': libs, 'organ': organ_of, 'reads24': total_lib.round(0).astype(np.int64),
                       'mapped24': mapped_lib.round(0).astype(np.int64), 'in_blocks24': inblk_lib.round(1)})
    lt['frac_mapped'] = (lt['mapped24'] / lt['reads24']).round(4)
    lt['frac_in_blocks'] = (lt['in_blocks24'] / lt['reads24']).round(4)
    lt.to_csv(a.out + '.libraries.tsv', sep='\t', index=False)
    with open(a.out + '.summary.txt', 'w') as f:
        print(f'libraries: {len(libs)}; blocks: {n_blocks}', file=f)
        print(f'distinct 24-nt sequences: {n_seq}; reads: {reads_seq.sum():.0f}', file=f)
        print(f'mapped with 1-{MAX_HITS} best hits (<= 1 mismatch): {usable.sum()} sequences, '
              f'{reads_seq[usable].sum():.0f} reads; unmapped: {(nhits == 0).sum()}; > {MAX_HITS} hits: {(nhits > MAX_HITS).sum()}',
              file=f)
        print(f'block siRNAs: {len(bs)} sequences ({len(bs) / n_seq:.1%} of distinct), {reads_seq[bs].sum():.0f} reads; '
              f'reads placed in blocks (proportional): {P.sum():.0f} ({P.sum() / reads_seq.sum():.1%} of all 24-nt reads)',
              file=f)
        print(f'block siRNAs by best mismatch: ' + ', '.join(f'{k} mm {np.sum(best_mm[bs] == k)}' for k in (0, 1)), file=f)
        print(f'block siRNAs by number of best hits: 1: {np.sum(nhits[bs] == 1)}, 2-5: {np.sum((nhits[bs] >= 2) & (nhits[bs] <= 5))}, '
              f'6-20: {np.sum(nhits[bs] >= 6)}', file=f)
        print(f'block siRNAs seen in 1 library: {np.sum(nlib_seq[bs] == 1)}; with 1 read: {np.sum(reads_seq[bs] < 1.5)}', file=f)
        print(f'blocks with >= 1 siRNA: {(n_sirnas_blk > 0).sum()} of {n_blocks}; median siRNAs per block '
              f'{np.median(n_sirnas_blk):.0f}', file=f)
        print('fraction of 24-nt reads in blocks per library: median '
              f'{lt["frac_in_blocks"].median():.3f} (min {lt["frac_in_blocks"].min():.3f}, max {lt["frac_in_blocks"].max():.3f})',
              file=f)
    log(open(a.out + '.summary.txt').read())


if __name__ == '__main__':
    main()
