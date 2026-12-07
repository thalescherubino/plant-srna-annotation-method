#!/usr/bin/env python3
"""Are hc-siRNA blocks special? Pol IV/RDR2 dependence of 24-nt reads inside blocks vs the 24-nt background.

count    one library: 24-nt reads aligned as in mutant_check.py (Bowtie 1 -v 1 -k 21 --best --strata; a read with
         n <= 20 best hits adds count/n at each hit; > 20 hits: not placed). Each hit is assigned, by the read
         midpoint, to the first category that contains it:
           block        hc-siRNA block (union of --mmap u and r, merge_placement_modes.py)
           cluster24    ShortStack cluster with DicerCall 24 (either mode), outside blocks
           cluster_oth  any other ShortStack cluster (DicerCall 21, 22, 23 or N; either mode)
           none         outside every cluster
         Writes <out>.cat.json (totals per category, plus reads with > 20 hits and unmapped 24-nt reads) and
         <out>.bins.tsv.gz: weighted 24-nt reads per 100-nt genome bin and category, for the background
         categories (blocks are compared as whole blocks by mutant_check.py).

compare  one pairing group, with mutant_check.py's size factors (<compare>.factors.tsv):
         - per category: genome share, share of wild-type 24-nt reads, enrichment (read share / genome share) and
           the share lost in the mutant (normalized sums);
         - per category, 100-nt bins with a wild-type mean >= --min-wt normalized reads: the distribution of
           log2((mut + 1) / (wt + 1)), and the share of bins that lose >= 50%, >= 75%, >= 90%; blocks taken
           from <compare>.blocks.tsv for the same statistics.
         Writes <out>.background.txt and <out>.background.tsv.

Usage: background_check.py count --tag lib.tag --index IDX --blocks union/rice.blocks.bed \
           --results ss_u/Results.txt ss_r/Results.txt --genome-fai genome.fa.fai --out bg/SRX1 [--threads 6]
       background_check.py compare --group Os-P17 --compare compare/Os-P17 --bg-dir bg/rice \
           --blocks union/rice.blocks.bed --results ... --genome-fai ... --out compare/Os-P17
"""
import argparse
import bisect
import collections
import csv
import gzip
import json
import math
import subprocess
import sys
import threading

CATS = ['block', 'cluster24', 'cluster_oth', 'none']
BIN = 100
MAX_HITS = 20


def merge(iv):
    iv.sort()
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def load_intervals(blocks, results):
    """per chrom: {cat: (starts, ends)} with 0-based half-open, merged intervals"""
    raw = {c: collections.defaultdict(list) for c in CATS[:3]}
    for line in open(blocks):
        c, s, e = line.split('\t')[:3]
        raw['block'][c].append((int(s), int(e)))
    for path in results:
        for r in csv.DictReader(open(path), delimiter='\t'):
            cat = 'cluster24' if r['DicerCall'] == '24' else 'cluster_oth'
            raw[cat][r['Chrom']].append((int(r['Start']) - 1, int(r['End'])))
    iv = {}
    for cat, d in raw.items():
        for c, v in d.items():
            m = merge(v)
            iv.setdefault(c, {})[cat] = ([x[0] for x in m], [x[1] for x in m])
    return iv


def bp(iv, fai):
    """genome bp per category after precedence (block > cluster24 > cluster_oth > none)"""
    size = sum(int(l.split('\t')[1]) for l in open(fai))
    length = lambda v: sum(e - s for s, e in merge([list(x) for x in v]))
    out = dict.fromkeys(CATS, 0)
    for c, d in iv.items():
        acc, prev = [], 0
        for cat in CATS[:3]:
            if cat in d:
                acc += list(zip(*d[cat]))
            cur = length(acc)
            out[cat] += cur - prev
            prev = cur
    out['none'] = size - sum(out[c] for c in CATS[:3])
    return out, size


def category(iv, c, mid):
    d = iv.get(c)
    if not d:
        return 'none'
    for cat in CATS[:3]:
        if cat in d:
            st, en = d[cat]
            k = bisect.bisect_right(st, mid) - 1
            if k >= 0 and mid < en[k]:
                return cat
    return 'none'


def count(a):
    iv = load_intervals(a.blocks, a.results)
    seqs, reads24 = [], 0
    for line in open(a.tag):
        s, n = line.rstrip('\n').split('\t')
        if len(s) == 24:
            seqs.append((s, int(n)))
            reads24 += int(n)
    cmd = ['bowtie', '-f', '-v', '1', '-k', str(MAX_HITS + 1), '--best', '--strata', '-p', str(a.threads),
           '--suppress', '5,6,7,8', a.index, '-']
    p = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
                         bufsize=1 << 20)

    def feed():
        for i, (s, _) in enumerate(seqs):
            p.stdin.write(f'>{i}\n{s}\n')
        p.stdin.close()
    threading.Thread(target=feed, daemon=True).start()
    tot = dict.fromkeys(CATS, 0.0)
    tot['over20'] = 0
    bins = collections.defaultdict(float)
    mapped = 0
    cur, hits, done = None, [], set()

    def flush(i, hits):
        nonlocal mapped
        n = seqs[i][1]
        if len(hits) > MAX_HITS:
            tot['over20'] += n
            return
        mapped += n
        w = n / len(hits)
        for c, pos in hits:
            mid = pos + 12
            cat = category(iv, c, mid)
            tot[cat] += w
            if cat != 'block':
                bins[(cat, c, mid // BIN)] += w

    for line in p.stdout:
        rid, _, chrom, off = line.rstrip('\n').split('\t')
        rid = int(rid)
        if rid != cur:
            if cur is not None:
                flush(cur, hits)
                done.add(cur)
            if rid in done:
                sys.exit(f'bowtie output not grouped by read (read {rid})')
            cur, hits = rid, []
        hits.append((chrom, int(off)))
    if cur is not None:
        flush(cur, hits)
    if p.wait() != 0:
        sys.exit('bowtie failed')
    tot['unmapped'] = reads24 - mapped - tot['over20']
    tot['reads24'] = reads24
    json.dump({k: round(v, 1) for k, v in tot.items()}, open(a.out + '.cat.json', 'w'), indent=1)
    with gzip.open(a.out + '.bins.tsv.gz', 'wt', compresslevel=3) as fh:
        for (cat, c, b), w in bins.items():
            fh.write(f'{cat}\t{c}\t{b}\t{w:.3f}\n')
    print(json.dumps(tot))


def q(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, int(p / 100 * len(v)))] if v else float('nan')


def compare(a):
    fac = list(csv.DictReader(open(a.compare + '.factors.tsv'), delimiter='\t'))
    norm = 'sf_mirna' if 'sf_mirna' in fac[0] else 'sf_nt21'
    libs = [(r['library'], r['role'], float(r[norm]), float(r['sf_nt21'])) for r in fac]
    srx = lambda x: x.rsplit('/', 1)[1]
    wt = [l for l in libs if l[1] == 'wild_type']
    mu = [l for l in libs if l[1] == 'mutant']
    iv = load_intervals(a.blocks, a.results)
    gbp, gsize = bp(iv, a.genome_fai)
    # aggregate shares
    cat = {l[0]: json.load(open(f'{a.bg_dir}/{srx(l[0])}.cat.json')) for l in libs}
    keys = CATS + ['over20', 'unmapped']

    def mean(group, k, i):
        return sum(cat[l[0]][k] / l[i] for l in group) / len(group)
    rows = []
    wt_tot = sum(mean(wt, k, 2) for k in keys)
    for k in keys:
        w, m = mean(wt, k, 2), mean(mu, k, 2)
        w21, m21 = mean(wt, k, 3), mean(mu, k, 3)
        gshare = gbp[k] / gsize if k in gbp else float('nan')
        rows.append(dict(category=k, genome_share=gshare, wt_read_share=w / wt_tot,
                         enrichment=(w / wt_tot) / gshare if k in gbp and gshare > 0 else float('nan'),
                         lost_mirna=1 - m / w if w else float('nan'), lost_nt21=1 - m21 / w21 if w21 else float('nan')))
    # locus-level: bins per background category; blocks from mutant_check output
    vals = collections.defaultdict(dict)
    for l in libs:
        with gzip.open(f'{a.bg_dir}/{srx(l[0])}.bins.tsv.gz', 'rt') as fh:
            for line in fh:
                c, ch, b, w = line.split('\t')
                vals[(c, ch, b)][l[0]] = float(w)
    dist = collections.defaultdict(list)
    for key, d in vals.items():
        w = sum(d.get(l[0], 0) / l[2] for l in wt) / len(wt)
        if w < a.min_wt:
            continue
        m = sum(d.get(l[0], 0) / l[2] for l in mu) / len(mu)
        dist[key[0]].append(math.log2((m + 1) / (w + 1)))
    col = 'mirna' if norm == 'sf_mirna' else 'nt21'
    for r in csv.DictReader(open(a.compare + '.blocks.tsv'), delimiter='\t'):
        if float(r[f'{col}_wt']) >= a.min_wt:
            dist['block'].append(float(r[f'{col}_log2fc']))
    lines = [f'group {a.group}: {len(mu)} mutant, {len(wt)} wild-type; normalization {col}', '',
             'category     genome%  WT 24-nt%  enrichment  lost(miRNA)  lost(21-nt)']
    for r in rows:
        lines.append(f"{r['category']:<11} {r['genome_share']:>8.2%} {r['wt_read_share']:>10.1%} {r['enrichment']:>11.1f}"
                     f" {r['lost_mirna']:>12.0%} {r['lost_nt21']:>12.0%}")
    lines += ['', f'loci with wild-type mean >= {a.min_wt} normalized reads (blocks: whole blocks; others: 100-nt bins)',
              'category     loci     p25    p50    p75   lost>=50%  lost>=75%  lost>=90%']
    tsv = []
    for c in CATS:
        v = dist.get(c, [])
        fr = lambda t: sum(x <= math.log2(1 - t) for x in v) / len(v) if v else float('nan')
        lines.append(f'{c:<11} {len(v):>6}  ' + ' '.join(f'{q(v, p):>6.2f}' for p in (25, 50, 75)) +
                     f'  {fr(.5):>9.1%}  {fr(.75):>9.1%}  {fr(.9):>9.1%}')
        tsv.append([a.group, c, len(v)] + [round(q(v, p), 3) for p in (25, 50, 75)] + [round(fr(t), 4) for t in (.5, .75, .9)])
    open(a.out + '.background.txt', 'w').write('\n'.join(lines) + '\n')
    with open(a.out + '.background.tsv', 'w') as fh:
        fh.write('group\tcategory\tgenome_share\twt_read_share\tenrichment\tlost_mirna\tlost_nt21\n')
        for r in rows:
            fh.write(f"{a.group}\t{r['category']}\t{r['genome_share']:.5f}\t{r['wt_read_share']:.4f}\t{r['enrichment']:.2f}"
                     f"\t{r['lost_mirna']:.4f}\t{r['lost_nt21']:.4f}\n")
        fh.write('\ngroup\tcategory\tloci\tp25\tp50\tp75\tlost50\tlost75\tlost90\n')
        for t in tsv:
            fh.write('\t'.join(map(str, t)) + '\n')
    print('\n'.join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('count')
    c.add_argument('--tag', required=True)
    c.add_argument('--index', required=True)
    c.add_argument('--threads', type=int, default=6)
    m = sub.add_parser('compare')
    m.add_argument('--group', required=True)
    m.add_argument('--compare', required=True, help='mutant_check.py compare prefix')
    m.add_argument('--bg-dir', required=True)
    m.add_argument('--min-wt', type=float, default=10)
    for s in (c, m):
        s.add_argument('--blocks', required=True)
        s.add_argument('--results', nargs='+', required=True, help='ShortStack Results.txt of each mode')
        s.add_argument('--genome-fai', required=True)
        s.add_argument('--out', required=True)
    a = ap.parse_args()
    count(a) if a.cmd == 'count' else compare(a)


if __name__ == '__main__':
    main()
