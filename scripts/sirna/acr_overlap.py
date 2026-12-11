#!/usr/bin/env python3
"""Enrichment or depletion of interval sets (hc-siRNA blocks, trans-target places) in ACRs, against shuffled ACRs.

Usage:
  acr_overlap.py --acr ACR.bed --genome GENOME.fa[.gz] --set NAME=FILE.bed [--set ...] --out OUTDIR
                 [--iter 1000] [--profile-iter 100] [--local 50000] [--seed 1] [--group-col 9] [--summit-col 7]

ACR.bed: tab-separated, '#' header lines allowed; chrom, start (0-based), end (exclusive); optional group column and
summit column (1-based column numbers; 0 = none). Set files: BED (chrom, start, end); intervals are merged here.

Nulls. Each ACR keeps its width and chromosome; a placement that overlaps an N run of >= 10 bp is redrawn:
  genome: start uniform over the chromosome;
  local:  centre moved uniformly within +-LOCAL bp of its own centre (keeps the ACR's neighbourhood).

Metrics, per set and ACR group:
  frac_acr_overlap  fraction of ACRs overlapping the set by >= 1 bp
  frac_acr_bp       fraction of ACR bases covered by the set
  frac_acr_flank1k  fraction of ACRs that do not overlap the set but have it within 1 kb (edge to edge)

Outputs (OUTDIR):
  overlap.tsv      observed, null mean and sd, observed/expected and two-sided empirical p, for both nulls
  profile.tsv      set coverage in 100-bp bins within +-5 kb of ACR summits: observed and local-null mean
  acr_nearest.tsv  per ACR: bases overlapped and distance to the nearest interval of each set
  sets.tsv         per set: intervals, bases, genome fraction
"""
import argparse
import gzip
import os
import re
import sys

import numpy as np

MINRUN = 10
FLANK = 1000
PROF_HALF, PROF_BIN = 5000, 100


def read_genome(path, chroms):
    """Lengths of all contigs; N runs (>= MINRUN) for the contigs in `chroms`."""
    op = gzip.open if path.endswith('.gz') else open
    lens, gaps = {}, {}
    name, buf, n = None, [], 0

    def flush():
        if name is None:
            return
        if name in chroms:
            seq = b''.join(buf)
            lens[name] = len(seq)
            g = [(m.start(), m.end()) for m in re.finditer(rb'[Nn]{%d,}' % MINRUN, seq)]
            gaps[name] = np.array(g, dtype=np.int64).reshape(-1, 2)
        else:
            lens[name] = n

    with op(path, 'rb') as fh:
        for line in fh:
            if line.startswith(b'>'):
                flush()
                name, buf, n = line[1:].split()[0].decode(), [], 0
            elif name in chroms:
                buf.append(line.rstrip())
            else:
                n += len(line.rstrip())
        flush()
    return lens, gaps


def merge(iv):
    if len(iv) == 0:
        return np.zeros((0, 2), dtype=np.int64)
    iv = iv[np.argsort(iv[:, 0], kind='stable')]
    s, e = iv[:, 0], iv[:, 1]
    cmax = np.maximum.accumulate(e)
    new = np.ones(len(iv), bool)
    new[1:] = s[1:] > cmax[:-1]
    idx = np.flatnonzero(new)
    return np.stack([s[new], np.maximum.reduceat(e, idx)], 1)


class Track:
    """Merged, sorted intervals on one contig."""

    def __init__(self, iv):
        iv = merge(np.asarray(iv, dtype=np.int64).reshape(-1, 2))
        self.s, self.e = iv[:, 0], iv[:, 1]
        self.cum = np.concatenate([[0], np.cumsum(self.e - self.s)])
        self.n = len(self.s)

    def cov(self, x):
        """Bases covered in [0, x), for an array x."""
        x = np.asarray(x, dtype=np.int64)
        out = np.zeros(x.shape, dtype=np.int64)
        if self.n == 0:
            return out
        i = np.searchsorted(self.s, x, 'right') - 1
        ok = i >= 0
        ii = i[ok]
        out[ok] = self.cum[ii] + np.minimum(x[ok], self.e[ii]) - self.s[ii]
        return out

    def overlap_bp(self, a, b):
        return self.cov(b) - self.cov(a)

    def dist(self, a, b):
        """Edge-to-edge distance to the nearest interval; 0 if overlapping."""
        if self.n == 0:
            return np.full(len(a), np.inf)
        ov = self.overlap_bp(a, b) > 0
        j = np.searchsorted(self.e, a, 'right') - 1
        dprev = np.where(j >= 0, a - self.e[np.maximum(j, 0)], np.inf)
        k = np.searchsorted(self.s, b, 'left')
        dnext = np.where(k < self.n, self.s[np.minimum(k, self.n - 1)] - b, np.inf)
        d = np.minimum(dprev, dnext).astype(float)
        d[ov] = 0.0
        return d


def read_bed(path, chroms):
    by = {}
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as fh:
        for line in fh:
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            f = line.rstrip('\n').split('\t')
            if f[0] in chroms:
                by.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    return {c: Track(by.get(c, [])) for c in chroms}


def read_acr(path, group_col, summit_col):
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            a, b = int(f[1]), int(f[2])
            sv = f[summit_col - 1] if summit_col else ''
            summit = int(sv) if sv.lstrip('-').isdigit() else (a + b) // 2   # no summit (e.g. 'NA'): use the centre
            if summit_col and not sv.lstrip('-').isdigit():
                read_acr.no_summit = getattr(read_acr, 'no_summit', 0) + 1
            group = f[group_col - 1] if group_col else 'all'
            rows.append((f[0], a, b, summit, group, f[3] if len(f) > 3 else f'acr{len(rows) + 1}'))
    return rows


def metrics(tracks, chrom_idx, a, b):
    """Per-ACR overlap bp and nearest distance for one set, given ACR positions a, b (arrays in ACR order)."""
    ov = np.zeros(len(a), dtype=np.int64)
    d = np.zeros(len(a), dtype=float)
    for c, idx in chrom_idx.items():
        t = tracks[c]
        ov[idx] = t.overlap_bp(a[idx], b[idx])
        d[idx] = t.dist(a[idx], b[idx])
    return ov, d


def summarize(ov, d, w, masks):
    out = {}
    for g, m in masks.items():
        out[(g, 'frac_acr_overlap')] = float(np.mean(ov[m] > 0))
        out[(g, 'frac_acr_bp')] = float(ov[m].sum() / w[m].sum())
        out[(g, 'frac_acr_flank1k')] = float(np.mean((ov[m] == 0) & (d[m] <= FLANK)))
    return out


def place(rng, a, b, L, gap_track, mode, local):
    """New start/end for ACRs a, b on one contig of length L."""
    w = b - a
    n = len(a)
    new_a = np.empty(n, dtype=np.int64)
    todo = np.arange(n)
    for _ in range(200):
        if mode == 'genome':
            s = rng.integers(0, L - w[todo] + 1)
        else:
            centre = (a[todo] + b[todo]) // 2 + rng.integers(-local, local + 1, size=len(todo))
            s = np.clip(centre - w[todo] // 2, 0, L - w[todo])
        new_a[todo] = s
        bad = gap_track.overlap_bp(s, s + w[todo]) > 0
        todo = todo[bad]
        if len(todo) == 0:
            break
    return new_a, new_a + w, len(todo)


def profile(tracks, chrom_idx, summit, lens):
    edges = np.arange(-PROF_HALF, PROF_HALF + 1, PROF_BIN)
    tot = np.zeros(len(edges) - 1)
    n = 0
    for c, idx in chrom_idx.items():
        x = np.clip(summit[idx][:, None] + edges[None, :], 0, lens[c])
        cv = tracks[c].cov(x.ravel()).reshape(x.shape)
        tot += np.diff(cv, axis=1).sum(0)
        n += len(idx)
    return tot / (n * PROF_BIN)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--acr', required=True)
    ap.add_argument('--genome', required=True)
    ap.add_argument('--set', action='append', required=True, help='NAME=FILE.bed')
    ap.add_argument('--out', required=True)
    ap.add_argument('--iter', type=int, default=1000)
    ap.add_argument('--profile-iter', type=int, default=100)
    ap.add_argument('--local', type=int, default=50000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--group-col', type=int, default=9)
    ap.add_argument('--summit-col', type=int, default=7)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    rows = read_acr(args.acr, args.group_col, args.summit_col)
    chroms = sorted({r[0] for r in rows})
    lens, gaps = read_genome(args.genome, set(chroms))
    gap_tracks = {c: Track(gaps.get(c, np.zeros((0, 2)))) for c in chroms}
    chrom = np.array([r[0] for r in rows])
    a0 = np.array([r[1] for r in rows], dtype=np.int64)
    b0 = np.array([r[2] for r in rows], dtype=np.int64)
    summit0 = np.array([r[3] for r in rows], dtype=np.int64)
    group = np.array([r[4] for r in rows])
    w = b0 - a0
    chrom_idx = {c: np.flatnonzero(chrom == c) for c in chroms}
    masks = {'all': np.ones(len(rows), bool)}
    for g in sorted(set(group)):
        masks[g] = group == g
    in_gap = sum(int((gap_tracks[c].overlap_bp(a0[i], b0[i]) > 0).sum()) for c, i in chrom_idx.items())
    print(f'ACRs: {len(rows)} on {len(chroms)} contigs; groups: '
          + ', '.join(f'{g} {int(m.sum())}' for g, m in masks.items()) + f'; overlapping N runs: {in_gap}; '
          f'no summit (centre used): {getattr(read_acr, "no_summit", 0)}', flush=True)

    sets = {}
    with open(os.path.join(args.out, 'sets.tsv'), 'w') as fh:
        fh.write('set\tintervals\tbases\tgenome_fraction_acr_contigs\n')
        gsize = sum(lens[c] for c in chroms)
        for spec in args.set:
            name, path = spec.split('=', 1)
            sets[name] = read_bed(path, set(chroms))
            nb = sum(t.n for t in sets[name].values())
            bp = sum(int(t.cum[-1]) for t in sets[name].values())
            fh.write(f'{name}\t{nb}\t{bp}\t{bp / gsize:.5f}\n')
            print(f'set {name}: {nb} merged intervals, {bp} bp ({bp / gsize:.3%} of the ACR contigs)', flush=True)

    # observed
    obs, per_acr = {}, {}
    for name, tr in sets.items():
        ov, d = metrics(tr, chrom_idx, a0, b0)
        per_acr[name] = (ov, d)
        obs[name] = summarize(ov, d, w, masks)
    prof_obs = {name: profile(tr, chrom_idx, summit0, lens) for name, tr in sets.items()}

    # nulls
    null = {m: {name: {} for name in sets} for m in ('genome', 'local')}
    prof_null = {name: [] for name in sets}
    unplaced = {'genome': 0, 'local': 0}
    for it in range(args.iter):
        for mode in ('genome', 'local'):
            a = np.empty_like(a0)
            b = np.empty_like(b0)
            for c, idx in chrom_idx.items():
                a[idx], b[idx], left = place(rng, a0[idx], b0[idx], lens[c], gap_tracks[c], mode, args.local)
                unplaced[mode] += left
            for name, tr in sets.items():
                ov, d = metrics(tr, chrom_idx, a, b)
                for k, v in summarize(ov, d, w, masks).items():
                    null[mode][name].setdefault(k, []).append(v)
                if mode == 'local' and it < args.profile_iter:
                    prof_null[name].append(profile(tr, chrom_idx, summit0 + (a - a0), lens))
        if (it + 1) % 100 == 0:
            print(f'iteration {it + 1}/{args.iter}', flush=True)
    print(f'placements still overlapping N runs after 200 redraws: {unplaced}', flush=True)

    with open(os.path.join(args.out, 'overlap.tsv'), 'w') as fh:
        fh.write('set\tacr_group\tn_acr\tmetric\tobserved\t'
                 'genome_mean\tgenome_sd\tgenome_obs_exp\tgenome_p\tlocal_mean\tlocal_sd\tlocal_obs_exp\tlocal_p\n')
        for name in sets:
            for (g, met), o in obs[name].items():
                line = [name, g, str(int(masks[g].sum())), met, f'{o:.5f}']
                for mode in ('genome', 'local'):
                    v = np.array(null[mode][name][(g, met)])
                    mu, sd = v.mean(), v.std(ddof=1)
                    hi = (1 + np.sum(v >= o)) / (len(v) + 1)
                    lo = (1 + np.sum(v <= o)) / (len(v) + 1)
                    p = min(1.0, 2 * min(hi, lo))
                    ratio = o / mu if mu > 0 else float('nan')
                    line += [f'{mu:.5f}', f'{sd:.5f}', f'{ratio:.3f}', f'{p:.4g}']
                fh.write('\t'.join(line) + '\n')

    edges = np.arange(-PROF_HALF, PROF_HALF + 1, PROF_BIN)
    with open(os.path.join(args.out, 'profile.tsv'), 'w') as fh:
        fh.write('set\tbin_start\tbin_end\tobserved_fraction\tlocal_null_fraction\n')
        for name in sets:
            pn = np.mean(prof_null[name], axis=0)
            for i in range(len(edges) - 1):
                fh.write(f'{name}\t{edges[i]}\t{edges[i + 1]}\t{prof_obs[name][i]:.5f}\t{pn[i]:.5f}\n')

    with open(os.path.join(args.out, 'acr_nearest.tsv'), 'w') as fh:
        fh.write('acr\tchrom\tstart\tend\tgroup\t' + '\t'.join(f'{n}_overlap_bp\t{n}_dist' for n in sets) + '\n')
        for i, r in enumerate(rows):
            vals = []
            for name in sets:
                ov, d = per_acr[name]
                vals += [str(int(ov[i])), 'NA' if np.isinf(d[i]) else str(int(d[i]))]
            fh.write('\t'.join([r[5], r[0], str(r[1]), str(r[2]), r[4]] + vals) + '\n')
    print('done', flush=True)


if __name__ == '__main__':
    sys.exit(main())
