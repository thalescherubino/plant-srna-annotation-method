#!/usr/bin/env python3
"""Per-base 24-nt read coverage inside hc-siRNA candidate clusters, from ShortStack 4 BAM files (added 2026-12-02).

For each library BAM (ShortStack 4.1 output, condensed reads: weight = XW:i), alignments of reads of exactly
--read-len nt (default 24) inside the clusters are added to a per-base coverage track, each library normalized to
reads per million of its kept reads (manifest), then summed over libraries ("summed RPM"). The ShortStack placement
tag XY:Z is kept per cluster: U = unique, P = multimapper placed by unique-read guidance (--mmap u), R = placed at
random, H = very high multiplicity (placed at random among a subset), others counted as 'other'.

Inputs:  --clusters  candidate TSV (hc_sirna_candidates.py: locus chrom start end, 1-based inclusive)
         --bamdir    folder with <library>.bam (+ .csi) from ShortStack;  --manifest  library_manifest.tsv (kept_reads)
Outputs: <out>.cov.npy      float32, all clusters' per-base coverage concatenated (summed RPM)
         <out>.index.tsv    locus chrom start end offset length, summed-RPM weight of 24-nt reads by XY class,
                            raw 24-nt read count, number of libraries with any 24-nt read in the cluster
Usage: cluster_coverage.py --clusters cand/tomato_u.tsv --bamdir results --manifest library_manifest.tsv \
         --threads 16 --out cores/tomato_u
Needs samtools on PATH and numpy.
"""
import argparse
import csv
import multiprocessing as mp
import os
import subprocess
import tempfile

import numpy as np

XY_CLASSES = ('U', 'P', 'R', 'H', 'other')

G = {}  # worker globals


def init(clusters_by_chrom, offsets_total, bed, read_len, ncl):
    G.update(cl=clusters_by_chrom, total=offsets_total, bed=bed, L=read_len, n=ncl)


def one_library(args):
    lib, bam, scale = args
    L = G['L']
    chroms, poss, ws, xys = [], [], [], []
    p = subprocess.Popen(['samtools', 'view', '-L', G['bed'], bam], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        f = line.split('\t', 11)
        cig = f[5]
        if cig != f'{L}M':  # exact-length, ungapped (ShortStack aligns ungapped with bowtie 1)
            continue
        w, xy = 1, 'other'
        for t in f[11].split('\t'):
            if t.startswith('XW:i:'):
                w = int(t[5:])
            elif t.startswith('XY:Z:'):
                xy = t[5:].strip()
        chroms.append(f[2])
        poss.append(int(f[3]))
        ws.append(w)
        xys.append(xy if xy in XY_CLASSES else 'other')
    if p.wait() != 0:
        raise RuntimeError(f'samtools failed on {bam}')
    diff = np.zeros(G['total'] + 1, dtype=np.float64)
    per_cl = np.zeros((G['n'], len(XY_CLASSES)), dtype=np.float64)
    raw = np.zeros(G['n'], dtype=np.int64)
    if poss:
        chroms = np.array(chroms)
        poss = np.array(poss, dtype=np.int64)
        ws = np.array(ws, dtype=np.float64)
        xyi = np.array([XY_CLASSES.index(x) for x in xys])
        for c in np.unique(chroms):
            if c not in G['cl']:
                continue
            starts, ends, offs, idx = G['cl'][c]
            m = chroms == c
            pos, w, k = poss[m], ws[m], xyi[m]
            j = np.searchsorted(starts, pos + L - 1, side='right') - 1  # last cluster starting at/before read end
            ok = (j >= 0)
            j = np.where(ok, j, 0)
            ok &= (pos <= ends[j])  # read overlaps that cluster
            pos, w, k, j = pos[ok], w[ok], k[ok], j[ok]
            a = np.maximum(pos, starts[j])
            b = np.minimum(pos + L - 1, ends[j]) + 1
            ga = offs[j] + (a - starts[j])
            gb = offs[j] + (b - starts[j])
            np.add.at(diff, ga, w * scale)
            np.add.at(diff, gb, -w * scale)
            np.add.at(per_cl, (idx[j], k), w * scale)
            np.add.at(raw, idx[j], w.astype(np.int64))
    return lib, np.cumsum(diff[:-1]).astype(np.float32), per_cl, raw


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--clusters', required=True)
    ap.add_argument('--bamdir', required=True)
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--read-len', type=int, default=24)
    ap.add_argument('--threads', type=int, default=16)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.clusters), delimiter='\t'))
    rows.sort(key=lambda r: (r['chrom'], int(r['start'])))
    offsets, total = [], 0
    for r in rows:
        offsets.append(total)
        total += int(r['end']) - int(r['start']) + 1
    by = {}
    for i, r in enumerate(rows):
        by.setdefault(r['chrom'], []).append((int(r['start']), int(r['end']), offsets[i], i))
    cl = {c: tuple(np.array(x, dtype=np.int64) for x in zip(*v)) for c, v in by.items()}

    man = {m['library_id']: float(m['kept_reads']) for m in csv.DictReader(open(a.manifest), delimiter='\t')}
    jobs = []
    for lib, depth in sorted(man.items()):
        bam = os.path.join(a.bamdir, lib + '.bam')
        if not os.path.exists(bam):
            raise SystemExit(f'missing BAM for library {lib}: {bam}')
        jobs.append((lib, bam, 1e6 / depth))

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with tempfile.NamedTemporaryFile('w', suffix='.bed', delete=False, dir=os.path.dirname(os.path.abspath(a.out))) as fh:
        for r in rows:
            fh.write(f"{r['chrom']}\t{int(r['start']) - 1}\t{r['end']}\n")
        bed = fh.name

    cov = np.zeros(total, dtype=np.float32)
    per = np.zeros((len(rows), len(XY_CLASSES)), dtype=np.float64)
    raw = np.zeros(len(rows), dtype=np.int64)
    nlib = np.zeros(len(rows), dtype=np.int64)
    try:
        with mp.get_context('fork').Pool(a.threads, initializer=init, initargs=(cl, total, bed, a.read_len, len(rows))) as pool:
            for i, (lib, c, p, r) in enumerate(pool.imap_unordered(one_library, jobs), 1):
                cov += c
                per += p
                raw += r
                nlib += (r > 0)
                print(f'{i}/{len(jobs)} {lib}', flush=True)
    finally:
        os.unlink(bed)

    np.save(a.out + '.cov.npy', cov)
    with open(a.out + '.index.tsv', 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['locus', 'chrom', 'start', 'end', 'offset', 'length'] + [f'rpm24_{x}' for x in XY_CLASSES]
                   + ['raw24_reads', 'n_libraries_24nt'])
        for i, r in enumerate(rows):
            w.writerow([r['locus'], r['chrom'], r['start'], r['end'], offsets[i], int(r['end']) - int(r['start']) + 1]
                       + [round(x, 4) for x in per[i]] + [int(raw[i]), int(nlib[i])])
    print(f'clusters={len(rows)} bases={total} libraries={len(jobs)} -> {a.out}.cov.npy, {a.out}.index.tsv')


if __name__ == '__main__':
    main()
