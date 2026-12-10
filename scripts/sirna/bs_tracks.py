#!/usr/bin/env python3
"""Per-position bisulfite methylation tracks in the format of meth_tracks.py (DIR/<chrom>.npz: calls, meth, ctx).

Input formats (--fmt):
  bed    CHROM POS POS+1 CONTEXT:COVERAGE LEVEL STRAND, no header (e.g. GEO GSE217602). POS is 1-based: with it,
         100% of sampled GSE217602 sites fall on a C (+) or G (-) with the file's context; read as 0-based, 24% do.
         Methylated calls = round(LEVEL * COVERAGE)
  methy  header 'chr pos strand context ratio total_C methy_C', pos 1-based (e.g. GEO GSE112258)
A + strand cytosine is stored at its C and a - strand cytosine at its G, as in meth_tracks.py. `ctx` is taken from the
reference (meth_tracks.reference_context). A site is dropped if the reference base is not C (+) or G (-), or if the
reference has no cytosine context there. Coverage is capped at 65535 (uint16).
Output: DIR/<chrom>.npz and DIR/stats.json (sites read, kept, dropped for base mismatch, context agreement for bed).

Usage: bs_tracks.py --fmt bed|methy --input FILE.gz --ref genome.fa --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from meth_tracks import reference_context  # noqa: E402

CTXN = {'CG': 1, 'CHG': 2, 'CHH': 3}


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path, 'rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if name is not None:
                    seqs[name] = np.frombuffer(b''.join(buf).upper(), np.uint8)
                name, buf = line[1:].split()[0].decode(), []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = np.frombuffer(b''.join(buf).upper(), np.uint8)
    return seqs


def chunks(a):
    if a.fmt == 'bed':
        cmd = f"zcat -f {a.input} | tr ':' '\\t'"
        p = subprocess.Popen(['bash', '-c', cmd], stdout=subprocess.PIPE)
        it = pd.read_csv(p.stdout, sep='\t', header=None, names=['chrom', 'start', 'end', 'fctx', 'cov', 'level', 'strand'],
                         usecols=['chrom', 'start', 'fctx', 'cov', 'level', 'strand'],
                         dtype={'chrom': str, 'start': np.int64, 'fctx': str, 'cov': np.int64, 'level': np.float64,
                                'strand': str}, chunksize=10_000_000)
        for t in it:
            t['meth'] = np.rint(t['level'] * t['cov']).astype(np.int64)
            t['pos'] = t['start'] - 1
            yield t[['chrom', 'pos', 'strand', 'cov', 'meth', 'fctx']]
    else:
        it = pd.read_csv(a.input, sep='\t', usecols=['chr', 'pos', 'strand', 'total_C', 'methy_C'],
                         dtype={'chr': str, 'pos': np.int64, 'strand': str, 'total_C': np.int64, 'methy_C': np.int64},
                         chunksize=10_000_000)
        for t in it:
            t = t.rename(columns={'chr': 'chrom', 'total_C': 'cov', 'methy_C': 'meth'})
            t['pos'] -= 1
            t['fctx'] = ''
            yield t[['chrom', 'pos', 'strand', 'cov', 'meth', 'fctx']]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--fmt', choices=['bed', 'methy'], required=True)
    ap.add_argument('--input', required=True)
    ap.add_argument('--ref', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ref = read_fasta(a.ref)
    ctx = {c: reference_context(s) for c, s in ref.items()}
    calls = {c: np.zeros(len(s), np.uint16) for c, s in ref.items()}
    meth = {c: np.zeros(len(s), np.uint16) for c, s in ref.items()}
    st = dict(sites=0, kept=0, unknown_contig=0, base_mismatch=0, no_context=0, ctx_checked=0, ctx_agree=0,
              zero_cov=0)
    for t in chunks(a):
        st['sites'] += len(t)
        for c, g in t.groupby('chrom', sort=False):
            if c not in ref:
                st['unknown_contig'] += len(g)
                continue
            pos = g['pos'].to_numpy()
            ok = (pos >= 0) & (pos < len(ref[c]))
            base = np.zeros(len(pos), np.uint8)
            base[ok] = ref[c][pos[ok]]
            plus = (g['strand'].to_numpy() == '+')
            good = ok & np.where(plus, base == ord('C'), base == ord('G'))
            st['base_mismatch'] += int((~good).sum())
            rc = np.zeros(len(pos), np.int8)
            rc[good] = ctx[c][pos[good]]
            st['no_context'] += int((good & (rc == 0)).sum())
            good &= rc > 0
            if a.fmt == 'bed':
                fc = g['fctx'].map(CTXN).fillna(0).to_numpy().astype(np.int8)
                st['ctx_checked'] += int(good.sum())
                st['ctx_agree'] += int((good & (fc == rc)).sum())
            cov = g['cov'].to_numpy()
            st['zero_cov'] += int((good & (cov <= 0)).sum())
            good &= cov > 0
            p = pos[good]
            calls[c][p] = np.minimum(cov[good], 65535)
            meth[c][p] = np.minimum(np.minimum(g['meth'].to_numpy()[good], cov[good]), 65535)
            st['kept'] += int(good.sum())
    for c in ref:
        np.savez(os.path.join(a.out, f'{c}.npz'), calls=calls[c], meth=meth[c], ctx=ctx[c])
    with open(os.path.join(a.out, 'stats.json'), 'w') as f:
        json.dump(st, f, indent=1)
    print(json.dumps(st), file=sys.stderr)


if __name__ == '__main__':
    main()
