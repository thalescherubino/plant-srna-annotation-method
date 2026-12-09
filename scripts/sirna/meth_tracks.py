#!/usr/bin/env python3
"""Per-position 5mC counts from aligned long reads with MM/ML tags (PacBio HiFi), one file per chromosome.

Reads: primary alignments with MAPQ >= --min-mapq (samtools view -F 0x904 -q MAPQ); reads with hard clips are skipped
(MM counts bases of the whole read). Calls: C+m only, i.e. the cytosine on the read's own strand (MM positions refer to
the read as sequenced; for reverse-strand alignments BAM SEQ is reverse-complemented first). A call is kept only if

  * the read base is aligned to the same reference base (CIGAR '=', or 'M' with equal bases), and
  * the cytosine context (CG, CHG, CHH) is the same in the read and in the reference.

So when the reads come from another genotype than the reference, only the cytosines both genotypes share are scored.
A kept call is methylated if ML >= --ml-cut (128, i.e. p > 0.5).

Output per chromosome: DIR/<chrom>.npz with, for every reference position (0-based), `calls` and `meth` (uint16) and
`ctx` (int8: 0 not a cytosine, 1 CG, 2 CHG, 3 CHH). A + strand cytosine sits on a C, a - strand cytosine on a G (its
context is read on the reverse strand). DIR/<chrom>.json holds read and call counts.

Usage: meth_tracks.py --bam BAM --ref genome.fa --chroms 1 2 3 --out DIR [--min-mapq 20]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

A, C, G, T, N = (ord(x) for x in 'ACGTN')
COMP = np.arange(256, dtype=np.uint8)
for _x, _y in zip(b'ACGTNacgtn', b'TGCANtgcan'):
    COMP[_x] = _y
OPS = {'M': 0, 'I': 1, 'D': 2, 'N': 3, 'S': 4, 'H': 5, 'P': 6, '=': 7, 'X': 8}
CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')
READ_OPS = np.array([1, 1, 0, 0, 1, 0, 0, 1, 1], bool)     # consumes the read: M I S = X
REF_OPS = np.array([1, 0, 1, 1, 0, 0, 0, 1, 1], bool)      # consumes the reference: M D N = X
ALIGNED = np.array([1, 0, 0, 0, 0, 0, 0, 1, 1], bool)      # read base placed on a reference base: M = X


def plus_context(s: np.ndarray) -> np.ndarray:
    """Context of a C at each position of s, read on this strand: 1 CG, 2 CHG, 3 CHH, 0 otherwise (incl. N)."""
    n1 = np.full(len(s), N, np.uint8); n1[:-1] = s[1:]
    n2 = np.full(len(s), N, np.uint8); n2[:-2] = s[2:]
    h1 = (n1 == A) | (n1 == C) | (n1 == T)
    h2 = (n2 == A) | (n2 == C) | (n2 == T)
    isc = s == C
    return np.where(isc & (n1 == G), 1, np.where(isc & h1 & (n2 == G), 2, np.where(isc & h1 & h2, 3, 0))).astype(np.int8)


def reference_context(s: np.ndarray) -> np.ndarray:
    """Context per reference position: + strand cytosines on C, - strand cytosines on G."""
    plus = plus_context(s)
    rc = COMP[s[::-1]]
    minus = plus_context(rc)[::-1]          # context of the C on the - strand at each position (a G on +)
    return np.where(plus > 0, plus, minus).astype(np.int8)


def load_chrom(ref: str, chrom: str) -> np.ndarray:
    fa = subprocess.run(['samtools', 'faidx', ref, chrom], capture_output=True, check=True).stdout
    seq = b''.join(fa.split(b'\n')[1:]).upper()
    return np.frombuffer(seq, np.uint8).copy()


def process_chrom(a, chrom: str):
    t0 = time.time()
    s = load_chrom(a.ref, chrom)
    L = len(s)
    ctx = reference_context(s)
    calls = np.zeros(L, np.uint32)
    meth = np.zeros(L, np.uint32)
    st = dict(chrom=chrom, length=L, reads=0, reads_hardclip=0, reads_no_tags=0, calls_cm=0, calls_kept=0,
              calls_not_aligned=0, calls_mismatch=0, calls_context_changed=0)
    buf_p, buf_m, nbuf = [], [], 0

    def flush():
        nonlocal buf_p, buf_m, nbuf
        if buf_p:
            p = np.concatenate(buf_p); m = np.concatenate(buf_m)
            np.add.at(calls, p, 1)
            np.add.at(meth, p[m], 1)
        buf_p, buf_m, nbuf = [], [], 0

    cmd = ['samtools', 'view', '-F', '0x904', '-q', str(a.min_mapq), a.bam, chrom]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, bufsize=1 << 24)
    for line in proc.stdout:
        f = line.rstrip(b'\n').split(b'\t')
        flag, pos, cigar, seq = int(f[1]), int(f[3]) - 1, f[5].decode(), f[9]
        st['reads'] += 1
        if 'H' in cigar:
            st['reads_hardclip'] += 1
            continue
        mm = ml = None
        for t in f[11:]:
            if t[:5] in (b'MM:Z:', b'Mm:Z:'):
                mm = t[5:].decode()
            elif t[:5] in (b'ML:B:', b'Ml:B:'):
                ml = t[7:]                       # after 'ML:B:C,'
        if not mm or ml is None:
            st['reads_no_tags'] += 1
            continue
        mlv = np.fromstring(ml.decode(), dtype=np.int64, sep=',') if ml else np.zeros(0, np.int64)
        rev = bool(flag & 16)
        sq = np.frombuffer(seq, np.uint8)
        Lr = len(sq)
        orig = COMP[sq[::-1]] if rev else sq
        # C+m entry and its offset in ML
        off, io, mv = 0, None, None
        for entry in mm.split(';'):
            if not entry:
                continue
            head, _, rest = entry.partition(',')
            sk = np.fromstring(rest, dtype=np.int64, sep=',') if rest else np.zeros(0, np.int64)
            if head[0] == 'C' and head[1] == '+' and head[2:].rstrip('?.') == 'm':
                cpos = np.flatnonzero(orig == C)
                j = np.cumsum(sk + 1) - 1
                ok = j < len(cpos)
                io = cpos[j[ok]]
                mv = mlv[off:off + len(sk)][ok]
            off += len(sk)
        if io is None or len(io) == 0:
            continue
        st['calls_cm'] += len(io)
        si = (Lr - 1 - io) if rev else io
        # CIGAR -> reference position and operation of every read base
        ops = CIGAR_RE.findall(cigar)
        n = np.array([int(x) for x, _ in ops], np.int64)
        o = np.array([OPS[y] for _, y in ops], np.int64)
        rl = n * READ_OPS[o]
        fl = n * REF_OPS[o]
        ref_start = pos + np.concatenate(([0], np.cumsum(fl)[:-1]))
        opi = np.repeat(np.arange(len(ops)), rl)
        within = np.arange(Lr) - np.repeat(np.cumsum(rl) - rl, rl)
        if len(opi) != Lr:                       # malformed record: skip it, count it
            st['reads_bad_cigar'] = st.get('reads_bad_cigar', 0) + 1
            st['calls_cm'] -= len(io)
            continue
        oc = o[opi[si]]
        aligned = ALIGNED[oc]
        st['calls_not_aligned'] += int((~aligned).sum())
        si, io, mv, oc = si[aligned], io[aligned], mv[aligned], oc[aligned]
        rp = ref_start[opi[si]] + within[si]
        inside = (rp >= 0) & (rp < L)
        si, io, mv, oc, rp = si[inside], io[inside], mv[inside], oc[inside], rp[inside]
        same_base = np.where(oc == OPS['X'], False, sq[si] == s[rp])      # '=' and 'M' with equal bases
        st['calls_mismatch'] += int((~same_base).sum())
        io, mv, rp = io[same_base], mv[same_base], rp[same_base]
        rctx = plus_context(orig)[io]          # context in the read, on the read strand
        keep = (rctx == ctx[rp]) & (rctx > 0)
        st['calls_context_changed'] += int((~keep).sum())
        buf_p.append(rp[keep]); buf_m.append(mv[keep] >= a.ml_cut)
        nbuf += int(keep.sum())
        st['calls_kept'] += int(keep.sum())
        if nbuf > 20_000_000:
            flush()
    flush()
    if proc.wait() != 0:
        raise RuntimeError(f'samtools view failed on {chrom}')
    if calls.max(initial=0) > np.iinfo(np.uint16).max:
        raise ValueError(f'{chrom}: coverage above 65535')
    np.savez_compressed(os.path.join(a.out, f'{chrom}.npz'), calls=calls.astype(np.uint16), meth=meth.astype(np.uint16),
                        ctx=ctx)
    for c, name in ((1, 'CG'), (2, 'CHG'), (3, 'CHH')):
        m = ctx == c
        st[f'{name}_sites'] = int(m.sum())
        st[f'{name}_sites_covered'] = int((calls[m] > 0).sum())
        st[f'{name}_calls'] = int(calls[m].sum())
        st[f'{name}_meth'] = int(meth[m].sum())
        st[f'{name}_level'] = round(st[f'{name}_meth'] / max(st[f'{name}_calls'], 1), 4)
    st['seconds'] = round(time.time() - t0, 1)
    with open(os.path.join(a.out, f'{chrom}.json'), 'w') as fh:
        json.dump(st, fh, indent=1)
    print(json.dumps(st), file=sys.stderr, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bam', required=True)
    ap.add_argument('--ref', required=True)
    ap.add_argument('--chroms', nargs='+', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-mapq', type=int, default=20)
    ap.add_argument('--ml-cut', type=int, default=128)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for chrom in a.chroms:
        if os.path.exists(os.path.join(a.out, f'{chrom}.json')):
            continue
        process_chrom(a, chrom)


if __name__ == '__main__':
    main()
