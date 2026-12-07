#!/usr/bin/env python3
"""Pol IV/RDR2 mutant check of hc-siRNA blocks (task 3 of the methylation plan; method in docs/decisions.md 2026-12-07).

Two steps.

count    one library (tag-count file SEQ<TAB>COUNT) -> 24-nt reads per block, plus the normalization counts.
         21- and 24-nt sequences are aligned with Bowtie 1 as ShortStack does (-v 1 -k 21 --best --strata). A read
         with n best hits (n <= 20) adds count/n to every block that holds the midpoint of a hit: proportional
         placement, neutral between ShortStack's u and r modes (the blocks are their union). Reads with > 20 best
         hits are dropped and counted. Also stored: reads in the file (all 18-34 nt), 21-nt reads that map to the
         genome, and exact matches to the miRNA panel per family (20-22-nt miRBase 23.1 sequences of 12 conserved
         families, pooled over rice, tomato and maize).
         Writes <out>.blocks.tsv (block, count24; blocks with no read are left out) and <out>.stats.json.

compare  one pairing group (mutant and wild-type libraries of one study, tissue and stage) -> per-block fold
         change under three normalizations, each a per-library size factor scaled to a geometric mean of 1:
           mirna   median over panel families of count / geometric mean of that family over the group's libraries
                   (DESeq-style); a family is used if it has >= --min-family reads in every library of the group
           nt21    21-nt reads that map to the genome
           rpm     all reads in the file (reference only: inflated by the loss of 24-nt reads)
         Per block: mean normalized 24-nt count of the wild-type and of the mutant libraries, log2((mut + 1) /
         (wt + 1)) and the share lost, 1 - mut / wt. A block is testable when its wild-type mean is >= --min-wt reads.
         Writes <out>.blocks.tsv, <out>.factors.tsv and <out>.summary.txt.

Usage: mutant_check.py count --tag lib.tag --index IDX --blocks union/rice.blocks.bed --panel mature.fa \
           --out counts/SRX123 [--threads 6]
       mutant_check.py compare --group Os-P17 --mutant counts/SRX1 counts/SRX2 --wild-type counts/SRX3 \
           --blocks union/rice.blocks.bed --out compare/Os-P17
Bowtie 1 must be on PATH for count.
"""
import argparse
import bisect
import collections
import json
import math
import re
import subprocess
import sys

FAMILIES = ['156', '159', '160', '164', '166', '167', '168', '171', '172', '319', '390', '396']
SPECIES = ('osa', 'sly', 'zma')
MAX_HITS = 20


def panel_from_mirbase(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]
        elif name:
            seqs[name] = seqs.get(name, '') + line
    panel = {}
    for n, s in seqs.items():
        m = re.match(r'(\w+)-miR(\d+)[a-z]*(-[35]p)?$', n)
        if m and m.group(1) in SPECIES and m.group(2) in FAMILIES and 20 <= len(s) <= 22:
            panel[s.upper().replace('U', 'T')] = m.group(2)
    return panel


def read_blocks(path):
    by_chrom = collections.defaultdict(list)
    for line in open(path):
        c, s, e, name = line.split('\t')[:4]
        by_chrom[c].append((int(s), int(e), name))
    out = {}
    for c, v in by_chrom.items():
        v.sort()
        out[c] = ([x[0] for x in v], [x[1] for x in v], [x[2] for x in v])
    return out


def count(a):
    panel = panel_from_mirbase(a.panel)
    blocks = read_blocks(a.blocks)
    stats = dict(tag=a.tag, reads=0, reads21=0, reads24=0, mapped21=0, mapped24=0, dropped24_over_20_hits=0,
                 reads24_in_blocks=0.0, panel={f: 0 for f in FAMILIES})
    seqs = []  # (seq, count) for 21 and 24 nt
    for line in open(a.tag):
        s, n = line.rstrip('\n').split('\t')
        n = int(n)
        stats['reads'] += n
        if s in panel:
            stats['panel'][panel[s]] += n
        if len(s) in (21, 24):
            stats['reads%d' % len(s)] += n
            seqs.append((s, n))
    cmd = ['bowtie', '-f', '-v', '1', '-k', str(MAX_HITS + 1), '--best', '--strata', '-p', str(a.threads),
           '--suppress', '5,6,7,8', a.index, '-']
    p = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
                         bufsize=1 << 20)

    import threading

    def feed():
        for i, (s, _) in enumerate(seqs):
            p.stdin.write(f'>{i}\n{s}\n')
        p.stdin.close()
    threading.Thread(target=feed, daemon=True).start()

    per_block = collections.defaultdict(float)
    cur, hits, done = None, [], set()  # bowtie 1 prints all hits of a read together; checked via 'done'

    def flush(i, hits):
        s, n = seqs[i]
        if len(s) == 21:
            stats['mapped21'] += n
            return
        if len(hits) > MAX_HITS:
            stats['dropped24_over_20_hits'] += n
            return
        stats['mapped24'] += n
        w = n / len(hits)
        for c, pos in hits:
            b = blocks.get(c)
            if not b:
                continue
            mid = pos + 12
            k = bisect.bisect_right(b[0], mid) - 1
            if k >= 0 and mid < b[1][k]:
                per_block[b[2][k]] += w
                stats['reads24_in_blocks'] += w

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
    with open(a.out + '.blocks.tsv', 'w') as fh:
        fh.write('block\tcount24\n')
        for k in sorted(per_block):
            fh.write(f'{k}\t{per_block[k]:.3f}\n')
    stats['reads24_in_blocks'] = round(stats['reads24_in_blocks'], 1)
    json.dump(stats, open(a.out + '.stats.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in stats.items() if k != 'panel'}))


def gmean(v):
    return math.exp(sum(math.log(x) for x in v) / len(v))


def q(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, int(p / 100 * len(v)))] if v else float('nan')


def compare(a):
    libs = [(x, 'mutant') for x in a.mutant] + [(x, 'wild_type') for x in a.wild_type]
    st = {x: json.load(open(x + '.stats.json')) for x, _ in libs}
    # size factors
    fam_ok = [f for f in FAMILIES if all(st[x]['panel'][f] >= a.min_family for x, _ in libs)]
    sf = {}
    if len(fam_ok) >= 3:
        g = {f: gmean([st[x]['panel'][f] for x, _ in libs]) for f in fam_ok}
        raw = {x: q([st[x]['panel'][f] / g[f] for f in fam_ok], 50) for x, _ in libs}
        sf['mirna'] = raw
    for key, field in (('nt21', 'mapped21'), ('rpm', 'reads')):
        sf[key] = {x: st[x][field] for x, _ in libs}
    for key in sf:
        g = gmean(list(sf[key].values()))
        sf[key] = {x: v / g for x, v in sf[key].items()}
    norms = list(sf)
    main = 'mirna' if 'mirna' in sf else 'nt21'

    counts = {x: {} for x, _ in libs}
    for x, _ in libs:
        with open(x + '.blocks.tsv') as fh:
            next(fh)
            for line in fh:
                b, c = line.split('\t')
                counts[x][b] = float(c)
    names = [l.split('\t')[3] for l in open(a.blocks)]
    mut = [x for x, r in libs if r == 'mutant']
    wt = [x for x, r in libs if r == 'wild_type']
    rows, summ = [], {n: [] for n in norms}
    for b in names:
        row = [b]
        testable = None
        for n in norms:
            w = sum(counts[x].get(b, 0) / sf[n][x] for x in wt) / len(wt)
            m = sum(counts[x].get(b, 0) / sf[n][x] for x in mut) / len(mut)
            lfc = math.log2((m + 1) / (w + 1))
            lost = 1 - m / w if w > 0 else float('nan')
            if n == main:
                testable = w >= a.min_wt
            row += [round(w, 2), round(m, 2), round(lfc, 3), round(lost, 4) if w > 0 else 'NA']
            if w >= a.min_wt:
                summ[n].append(lfc)
        rows.append(row + ['yes' if testable else 'no'])
    with open(a.out + '.blocks.tsv', 'w') as fh:
        hdr = ['block'] + [f'{n}_{k}' for n in norms for k in ('wt', 'mut', 'log2fc', 'lost')] + [f'testable_{main}']
        fh.write('\t'.join(hdr) + '\n')
        for r in rows:
            fh.write('\t'.join(map(str, r)) + '\n')
    with open(a.out + '.factors.tsv', 'w') as fh:
        fh.write('library\trole\t' + '\t'.join(f'sf_{n}' for n in norms) +
                 '\treads\tmapped21\tmapped24\treads24_in_blocks\tdropped24_over_20_hits\n')
        for x, r in libs:
            s = st[x]
            fh.write(f'{x}\t{r}\t' + '\t'.join(f'{sf[n][x]:.4f}' for n in norms) +
                     f"\t{s['reads']}\t{s['mapped21']}\t{s['mapped24']}\t{s['reads24_in_blocks']}\t{s['dropped24_over_20_hits']}\n")
    ratio = lambda n: gmean([sf[n][x] for x in mut]) / gmean([sf[n][x] for x in wt])
    lines = [f'group {a.group}: {len(mut)} mutant, {len(wt)} wild-type libraries; blocks {len(names)}',
             f'miRNA panel families used (>= {a.min_family} reads in every library): {len(fam_ok)} {",".join(fam_ok)}',
             'mutant / wild-type size-factor ratio: ' + ', '.join(f'{n} {ratio(n):.3f}' for n in norms),
             f'24-nt share of reads: mutant {sum(st[x]["reads24"] for x in mut) / sum(st[x]["reads"] for x in mut):.3f}, '
             f'wild type {sum(st[x]["reads24"] for x in wt) / sum(st[x]["reads"] for x in wt):.3f}', '',
             f'testable blocks (wild-type mean >= {a.min_wt} normalized reads) and log2 fold change, mutant / wild type:',
             'norm   testable  p5      p25     p50     p75     p95     lost>=50%  lost>=75%  lost>=90%']
    for n in norms:
        v = summ[n]
        frac = lambda t: sum(x <= math.log2(1 - t) for x in v) / len(v) if v else float('nan')
        lines.append(f'{n:<6} {len(v):>8}  ' + '  '.join(f'{q(v, p):>6.2f}' for p in (5, 25, 50, 75, 95)) +
                     f'  {frac(0.5):>9.1%}  {frac(0.75):>9.1%}  {frac(0.9):>9.1%}')
    open(a.out + '.summary.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('count')
    c.add_argument('--tag', required=True)
    c.add_argument('--index', required=True)
    c.add_argument('--blocks', required=True, help='BED of blocks (merge_placement_modes.py .blocks.bed)')
    c.add_argument('--panel', required=True, help='miRBase mature.fa')
    c.add_argument('--out', required=True)
    c.add_argument('--threads', type=int, default=6)
    m = sub.add_parser('compare')
    m.add_argument('--group', required=True)
    m.add_argument('--mutant', nargs='+', required=True, help='count prefixes')
    m.add_argument('--wild-type', nargs='+', required=True, help='count prefixes')
    m.add_argument('--blocks', required=True)
    m.add_argument('--min-family', type=int, default=50)
    m.add_argument('--min-wt', type=float, default=10)
    m.add_argument('--out', required=True)
    a = ap.parse_args()
    count(a) if a.cmd == 'count' else compare(a)


if __name__ == '__main__':
    main()
