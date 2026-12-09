#!/usr/bin/env python3
"""Stricter siRNA trans-target sets, compared with chromatin-matched controls.

Starts from the target windows and controls of region_meth.py, with the CHG level, CHH level and distance to
euchromatin of target_context.py (PREFIX.dist.tsv.gz). For every window it adds:
  exact24      : window positions where any 24-nt read of any library matches exactly (either strand)
  clear-source : block siRNAs with exactly one perfect genome match, inside one block, and <= CAP matches,
                 that match the window with <= 2 mismatches (source block, reads, fewest mismatches)
  multi        : other block siRNAs with <= CAP matches that match the window with <= 2 mismatches
  capped       : block siRNAs with > CAP matches that match with <= 2 mismatches (aligned only to S2 windows and
                 controls, which keeps the alignment small)
Target sets (each a subset of the one before):
  S0  all target windows (outside every sRNA cluster)
  S1  no exact 24-nt read in the window: no sign that the window makes siRNAs itself
  S2  S1 + matched by at least one clear-source siRNA
  S3  S2 + matched only by clear-source siRNAs of one block (no multi or capped siRNA)
Control pools: all controls, and clean controls (no exact 24-nt read and no block-siRNA match <= 2 mismatches).
Comparison: every target is paired with a control drawn from the same stratum: location class (distance to
euchromatin 0, 1-1,000 bp or > 1 kb) x CHG bin (width 0.1). Rows are reported per location class and for all
locations together. Reported: median CHH of the targets, median CHH of the matched controls (mean over draws), the
difference and a bootstrap 95% interval.

Usage: strict_targets.py --dist PREFIX.dist.tsv.gz --genome genome.fa --step1 STEP1_PREFIX --step2 STEP2_PREFIX
           --manifest library_manifest.tsv --condensed-dir DIR --blocks release_blocks.tsv --out PREFIX
       strict_targets.py --out PREFIX --from-windows      (comparisons only, from PREFIX.strict_windows.tsv.gz)
Outputs: PREFIX.strict_windows.tsv.gz, PREFIX.strict_counts.tsv, PREFIX.strict_compare.tsv
"""
import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from block_sirnas import K, LUT, read_library  # noqa: E402

LOCS = [('next to euchromatin', -1, 0), ('1-1,000 bp', 0, 1000), ('>1 kb', 1000, np.inf), ('all', -1, np.inf)]


def log(*m):
    print(time.strftime('%H:%M:%S'), *m, file=sys.stderr, flush=True)


def window_seqs(fa, chrom, start, end):
    fai = pd.read_csv(fa + '.fai', sep='\t', header=None, usecols=[0, 1, 2, 3], names=['name', 'len', 'off', 'lb'],
                      dtype={'name': str}).set_index('name')
    seqs = [b''] * len(chrom)
    with open(fa, 'rb') as f:
        for c, idx in pd.Series(np.arange(len(chrom))).groupby(chrom).indices.items():
            r = fai.loc[c]
            n = int(r['len'])
            f.seek(int(r['off']))
            s = f.read(n + n // int(r['lb']) + 2).replace(b'\n', b'').replace(b'\r', b'')[:n].upper()
            for i in idx:
                seqs[i] = s[start[i]:end[i]]
    return seqs


def load_reads(manifest, cdir, workers):
    libs = pd.read_csv(manifest, sep='\t', dtype=str)['library_id'].tolist()
    codes, cnts = [], []
    with ProcessPoolExecutor(workers) as ex:
        for c, n in ex.map(read_library, [os.path.join(cdir, f'{x}.fa.gz') for x in libs]):
            codes.append(c)
            cnts.append(n)
    codes, cnts = np.concatenate(codes), np.concatenate(cnts)
    u, inv = np.unique(codes, return_inverse=True)
    return u, np.bincount(inv, weights=cnts).astype(np.int64), len(libs)


def exact_hits(seqs, reads, counts):
    """Per window: positions with an exact 24-nt read (either strand) and the summed reads at them."""
    lens = np.fromiter((len(s) for s in seqs), np.int64, len(seqs))
    off = np.zeros(len(seqs), np.int64)
    off[1:] = np.cumsum(lens + 1)[:-1]
    b = LUT[np.frombuffer(b'N'.join(seqs) + b'N', np.uint8)]
    L = len(b)
    n = L - K + 1
    bad = np.concatenate([[0], np.cumsum(b > 3, dtype=np.int64)])
    valid = (bad[K:K + n] - bad[:n]) == 0
    del bad
    bb = np.where(b > 3, 0, b).astype(np.uint64)
    cc = np.uint64(3) - bb
    hit = np.zeros(L, np.int64)
    for arr, js in ((bb, range(K)), (cc, range(K - 1, -1, -1))):
        q = np.zeros(n, np.uint64)
        for j in js:
            np.left_shift(q, np.uint64(2), out=q)
            np.bitwise_or(q, arr[j:j + n], out=q)
        i = np.minimum(np.searchsorted(reads, q), len(reads) - 1)
        m = valid & (reads[i] == q)
        hit[:n][m] += counts[i[m]]
        del q, i, m
    return np.add.reduceat((hit > 0).astype(np.int64), off), np.add.reduceat(hit, off)


def write_fasta(path, names, seqs):
    with open(path, 'w') as f:
        for nm, s in zip(names, seqs):
            f.write(f'>{nm}\n{s if isinstance(s, str) else s.decode()}\n')


def bowtie_build(a, fa, prefix):
    subprocess.run([a.bowtie + '-build', '--threads', str(min(a.threads, 8)), '-q', fa, prefix], check=True)


def bowtie_links(a, idx, fasta, chunk=20_000_000):
    """Yield DataFrames (sid, win, mm) of all <= 2-mismatch alignments."""
    cmd = [a.bowtie, '-f', '-v', '2', '-a', '-p', str(a.threads), '--suppress', '2,4,5,6,7', idx, fasta]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    for ch in pd.read_csv(p.stdout, sep='\t', header=None, names=['sid', 'win', 'mm'], dtype={'sid': np.int64,
                          'win': str, 'mm': str}, keep_default_na=False, chunksize=chunk):
        yield pd.DataFrame({'sid': ch['sid'].to_numpy(), 'win': ch['win'].str[1:].astype(np.int64).to_numpy(),
                            'mm': ch['mm'].str.count('>').to_numpy(np.int8)})
    err = p.stderr.read().decode()
    if p.wait() != 0:
        raise RuntimeError(f'bowtie failed: {err[-2000:]}')


def compare(tg, pool, rng, reps):
    """Targets vs controls of the same stratum (location class x CHG bin); returns dict or None."""
    pb = pool['stratum'].to_numpy()
    have = np.bincount(pb, minlength=30)
    t = tg[have[tg['stratum'].to_numpy()] >= 5]
    if len(t) < 20:
        return None
    tc, tb = t['CHH'].to_numpy(), t['stratum'].to_numpy()
    order = np.argsort(pb, kind='stable')
    st = np.searchsorted(pb[order], np.arange(31))
    pc = pool['CHH'].to_numpy()
    cm, diffs = [], []
    for r in range(reps):
        ti = np.arange(len(tc)) if r == 0 else rng.integers(0, len(tc), len(tc))
        lo, hi = st[tb[ti]], st[tb[ti] + 1]
        ci = order[lo + (rng.random(len(ti)) * (hi - lo)).astype(np.int64)]
        c = np.median(pc[ci])
        cm.append(c)
        if r > 0:
            diffs.append(np.median(tc[ti]) - c)
    tmed, cmed = float(np.median(tc)), float(np.mean(cm))
    return {'n': len(t), 'n_unmatched': len(tg) - len(t), 'target_CHH': tmed, 'control_CHH': cmed,
            'difference': tmed - cmed, 'ci_low': float(np.percentile(diffs, 2.5)),
            'ci_high': float(np.percentile(diffs, 97.5))}


def build_windows(a):
    """Exact-read check, siRNA alignments to the windows and per-window evidence; writes PREFIX.strict_windows.tsv.gz."""
    tmp = a.out + '.tmp'
    os.makedirs(tmp, exist_ok=True)

    W = pd.read_csv(a.dist, sep='\t', dtype={'chrom': str})
    W = W[W['set'].isin(['target', 'control:target'])].reset_index(drop=True)
    W['start'], W['end'] = W['start'].astype(np.int64), W['end'].astype(np.int64)
    log(f'windows: {int((W["set"] == "target").sum())} targets, {int((W["set"] == "control:target").sum())} controls')
    seqs = window_seqs(a.genome, W['chrom'].to_numpy(), W['start'].to_numpy(), W['end'].to_numpy())

    reads, counts, nlib = load_reads(a.manifest, a.condensed_dir, a.workers)
    log(f'{nlib} libraries: {len(reads)} distinct 24-nt reads')
    W['exact24_pos'], W['exact24_reads'] = exact_hits(seqs, reads, counts)
    del reads, counts
    log('exact 24-nt read check done')

    S = pd.read_csv(a.step1 + '.sirnas.tsv.gz', sep='\t', usecols=['sid', 'seq', 'reads', 'n_best_hits', 'best_mm',
                                                                     'n_blocks'])
    P = pd.read_csv(a.step2 + '.per_sirna.tsv.gz', sep='\t', usecols=['sid', 'capped'])
    S = S.merge(P, on='sid', how='left')
    S['capped'] = S['capped'].fillna(0).astype(np.int8)
    S['clear'] = (S['best_mm'] == 0) & (S['n_best_hits'] == 1) & (S['n_blocks'] == 1) & (S['capped'] == 0)
    sb = pd.read_csv(a.step1 + '.sirna_blocks.tsv.gz', sep='\t')
    sb = sb[sb['sid'].isin(S.loc[S['clear'], 'sid'])].drop_duplicates('sid')
    blk = pd.read_csv(a.blocks, sep='\t', usecols=['id', 'mutant_label', 'phas24'], dtype=str)
    bid = {x: i for i, x in enumerate(blk['id'])}
    S['src'] = S['sid'].map(dict(zip(sb['sid'], sb['block'].map(bid)))).fillna(-1).astype(np.int64)
    log(f'block siRNAs: {len(S)}; clear-source {int(S["clear"].sum())}; capped {int(S["capped"].sum())}')

    write_fasta(f'{tmp}/windows.fa', [f'w{i}' for i in range(len(W))], seqs)
    del seqs
    bowtie_build(a, f'{tmp}/windows.fa', f'{tmp}/windows')
    nc = S[S['capped'] == 0]
    write_fasta(f'{tmp}/uncapped.fa', nc['sid'], nc['seq'])
    sidx = pd.Index(S['sid'])
    clear_a, reads_a, src_a = S['clear'].to_numpy(), S['reads'].to_numpy(np.float64), S['src'].to_numpy()
    parts = []
    for ch in bowtie_links(a, f'{tmp}/windows', f'{tmp}/uncapped.fa'):
        k = sidx.get_indexer(ch['sid'])
        ch['clear'], ch['reads'], ch['src'] = clear_a[k], reads_a[k], src_a[k]
        parts.append(ch)
    Lk = pd.concat(parts, ignore_index=True)
    log(f'uncapped links: {len(Lk)}')
    c = Lk[Lk['clear']]
    g = c.groupby('win')
    agg = pd.DataFrame({'clear_n': g.size(), 'clear_reads': g['reads'].sum(), 'clear_minmm': g['mm'].min(),
                        'n_src': g['src'].nunique(), 'src': g['src'].first()})
    m = Lk[~Lk['clear']].groupby('win')
    agg = agg.join(pd.DataFrame({'multi_n': m.size(), 'multi_reads': m['reads'].sum(), 'multi_minmm': m['mm'].min()}),
                   how='outer')
    W = W.join(agg)
    for col in ('clear_n', 'multi_n', 'n_src'):
        W[col] = W[col].fillna(0).astype(np.int64)
    W['clear_reads'] = W['clear_reads'].fillna(0.0)
    W['multi_reads'] = W['multi_reads'].fillna(0.0)
    W['src'] = W['src'].fillna(-1).astype(np.int64)
    lab = blk['mutant_label'].to_numpy()
    W['src_block'] = np.where(W['src'] >= 0, blk['id'].to_numpy()[np.maximum(W['src'], 0)], '')
    W['src_label'] = np.where(W['n_src'] == 1, lab[np.maximum(W['src'], 0)], np.where(W['n_src'] > 1, 'several', ''))
    del Lk, parts, c, agg

    tgt, ctl = W['set'] == 'target', W['set'] == 'control:target'
    W['S1'] = tgt & (W['exact24_pos'] == 0)
    W['S2'] = W['S1'] & (W['clear_n'] > 0)
    sub = W.index[W['S2'] | ctl]
    write_fasta(f'{tmp}/sub.fa', [f'w{i}' for i in sub],
                window_seqs(a.genome, W.loc[sub, 'chrom'].to_numpy(), W.loc[sub, 'start'].to_numpy(),
                            W.loc[sub, 'end'].to_numpy()))
    bowtie_build(a, f'{tmp}/sub.fa', f'{tmp}/sub')
    cp = S[S['capped'] == 1]
    write_fasta(f'{tmp}/capped.fa', cp['sid'], cp['seq'])
    cap_min = pd.Series(dtype=np.float64)
    for ch in bowtie_links(a, f'{tmp}/sub', f'{tmp}/capped.fa'):
        cm = ch.groupby('win')['mm'].min()
        cap_min = cm if cap_min.empty else pd.concat([cap_min, cm]).groupby(level=0).min()
    W['capped_minmm'] = cap_min.reindex(W.index)
    W.loc[~W.index.isin(sub), 'capped_minmm'] = np.nan
    log(f'capped siRNAs hit {cap_min.size} of {len(sub)} S2 windows and controls')
    W['S3'] = W['S2'] & (W['multi_n'] == 0) & W['capped_minmm'].isna() & (W['n_src'] == 1)
    W['clean'] = ctl & (W['exact24_pos'] == 0) & (W['clear_n'] == 0) & (W['multi_n'] == 0) & W['capped_minmm'].isna()
    W.drop(columns=['src']).to_csv(a.out + '.strict_windows.tsv.gz', sep='\t', index=False, float_format='%.4g')
    return W


def comparisons(W, a, rng):
    """Target sets vs location- and CHG-matched controls; writes PREFIX.strict_counts.tsv and PREFIX.strict_compare.tsv."""
    tgt, ctl = W['set'] == 'target', W['set'] == 'control:target'
    ok = W['CHH'].notna() & W['CHG'].notna()
    loc = np.select([W['dist'] <= 0, W['dist'] <= 1000], [0, 1], 2)
    W = W.assign(stratum=loc * 10 + np.minimum((W['CHG'].fillna(0) * 10).astype(np.int64), 9))
    T = W[tgt & ok]
    mms = ((1, '1 mm'), (2, '2 mm'), ((1, 2), '1-2 mm'))
    groups = [('S0 all targets', lab, T[T['min_mm'].isin(np.atleast_1d(mm))]) for mm, lab in ((0, '0 mm'),) + mms]
    for s, col in (('S1 no exact read', 'min_mm'), ('S2 clear source', 'clear_minmm'), ('S3 one source only', 'clear_minmm')):
        x = T[T[s.split()[0]].astype(bool)]
        groups += [(s, lab, x[x[col].isin(np.atleast_1d(mm))]) for mm, lab in mms]
    x = T[T['S2'].astype(bool)]
    groups.append(('S2 by source block', 'Pol IV-dependent', x[x['src_label'] == 'dependent']))
    groups.append(('S2 by source block', 'independent or intermediate',
                   x[x['src_label'].isin(['independent', 'intermediate'])]))
    groups.append(('S2 by source block', 'not testable', x[x['src_label'] == 'not_testable']))
    if len(x) >= 4:
        q = pd.qcut(x['clear_reads'].rank(method='first'), 4, labels=False)
        for i in range(4):
            y = x[q == i]
            groups.append(('S2 by clear-source reads',
                           f'q{i + 1} ({y["clear_reads"].min():.3g}-{y["clear_reads"].max():.3g})', y))
    pools = {'all controls': W[ctl & ok], 'clean controls': W[W['clean'].astype(bool) & ok]}
    rows, counts_rows = [], []
    for setname, grp, d in groups:
        for loc_name, lo, hi in LOCS:
            dl = d[(d['dist'] > lo) & (d['dist'] <= hi)]
            counts_rows.append({'set': setname, 'group': grp, 'location': loc_name, 'windows': len(dl)})
            if len(dl) > a.max_n:
                dl = dl.sample(a.max_n, random_state=a.seed)
            for pname, pool in pools.items():
                pl = pool[(pool['dist'] > lo) & (pool['dist'] <= hi)]
                r = compare(dl, pl, rng, a.reps)
                if r:
                    rows.append({'set': setname, 'group': grp, 'location': loc_name, 'controls': pname,
                                 'control_pool': len(pl), **r})
    for pname, pool in pools.items():
        for loc_name, lo, hi in LOCS:
            counts_rows.append({'set': 'controls', 'group': pname, 'location': loc_name,
                                'windows': int(((pool['dist'] > lo) & (pool['dist'] <= hi)).sum())})
    pd.DataFrame(counts_rows).to_csv(a.out + '.strict_counts.tsv', sep='\t', index=False)
    pd.DataFrame(rows).to_csv(a.out + '.strict_compare.tsv', sep='\t', index=False, float_format='%.4g')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dist', help='PREFIX.dist.tsv.gz of target_context.py')
    ap.add_argument('--genome', help='genome FASTA with .fai')
    ap.add_argument('--step1', help='prefix of block_sirnas.py outputs')
    ap.add_argument('--step2', help='prefix of sirna_targets.py outputs')
    ap.add_argument('--manifest')
    ap.add_argument('--condensed-dir')
    ap.add_argument('--blocks', help='release blocks TSV (id, mutant_label, phas24)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--bowtie', default='bowtie')
    ap.add_argument('--threads', type=int, default=16)
    ap.add_argument('--workers', type=int, default=8, help='processes reading the libraries')
    ap.add_argument('--reps', type=int, default=50)
    ap.add_argument('--max-n', type=int, default=200_000, help='targets per comparison (random subsample above)')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--from-windows', action='store_true',
                    help='skip the alignments; recompute the comparisons from PREFIX.strict_windows.tsv.gz')
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    if a.from_windows:
        W = pd.read_csv(a.out + '.strict_windows.tsv.gz', sep='\t', dtype={'chrom': str, 'src_label': str})
        W['src_label'] = W['src_label'].fillna('')
    else:
        need = ('dist', 'genome', 'step1', 'step2', 'manifest', 'condensed_dir', 'blocks')
        missing = [x for x in need if not getattr(a, x)]
        if missing:
            ap.error('missing: ' + ', '.join('--' + x.replace('_', '-') for x in missing))
        W = build_windows(a)
    comparisons(W, a, rng)
    log('done')


if __name__ == '__main__':
    main()
