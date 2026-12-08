#!/usr/bin/env python3
"""Per-block labels of hc-siRNA blocks: Pol IV/RDR2 mutant result, 24-PHAS overlap and library/organ support.

Inputs
  --blocks    merge_placement_modes.py <sp>.blocks.tsv (union of --mmap u and r blocks)
  --compare   mutant_check.py compare prefixes of the groups used for the label (one per group)
  --cand      hc_sirna_candidates.py tables of both modes (n_libraries, n_organs, organs per ShortStack cluster)
  --phas      24-PHAS loci as BED (0-based, half-open; name in column 4)

Mutant label (rule of 2026-12-08, docs/decisions.md): in each group a block is testable when its normalized
wild-type mean is >= 10 reads (mutant_check.py, miRNA-panel normalization); there it is
  dependent     log2((mut + 1) / (wt + 1)) <= -2      (loses >= 75%)
  independent   log2 fold change > -1                 (loses < 50%)
  intermediate  in between.
The block takes the label given by more than half of the groups where it is testable; otherwise intermediate;
not_testable when no group can test it.

Library and organ support is that of the ShortStack cluster(s) the block came from (maximum over its source
clusters in either mode; 100-library annotation set, a library supports a cluster at >= 1 RPM).

Writes <out>.tsv (one row per block) and <out>.summary.txt.

Usage: hc_sirna_labels.py --blocks union/rice.blocks.tsv --compare compare/Os-P01 compare/Os-P02 ... \
         --cand cand/rice_u.tsv cand/rice_r.tsv --phas rice_24phas_individual.bed --out labels/rice
"""
import argparse
import bisect
import collections
import csv
import statistics


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--blocks', required=True)
    ap.add_argument('--compare', nargs='+', required=True)
    ap.add_argument('--cand', nargs='+', required=True)
    ap.add_argument('--phas', required=True)
    ap.add_argument('--min-wt', type=float, default=10)
    ap.add_argument('--dependent', type=float, default=-2.0, help='log2FC at or below which a block is dependent')
    ap.add_argument('--independent', type=float, default=-1.0, help='log2FC above which a block is independent')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    blocks = list(csv.DictReader(open(a.blocks), delimiter='\t'))

    # mutant results per group
    res = collections.defaultdict(list)   # block -> [(group, log2fc)]
    groups = []
    for prefix in a.compare:
        g = prefix.rsplit('/', 1)[-1]
        groups.append(g)
        for r in csv.DictReader(open(prefix + '.blocks.tsv'), delimiter='\t'):
            if float(r['mirna_wt']) >= a.min_wt:
                res[r['block']].append((g, float(r['mirna_log2fc'])))

    def call(x):
        return 'dependent' if x <= a.dependent else 'independent' if x > a.independent else 'intermediate'

    # cluster support
    sup = {}
    for path in a.cand:
        for r in csv.DictReader(open(path), delimiter='\t'):
            prev = sup.get(r['locus'])
            cur = (int(r['n_libraries']), int(r['n_organs']), r['organs'])
            if prev is None or cur[:2] > prev[:2]:
                sup[r['locus']] = cur

    # 24-PHAS intervals
    ph = collections.defaultdict(list)
    for line in open(a.phas):
        c, s, e, name = line.rstrip('\n').split('\t')[:4]
        ph[c].append((int(s), int(e), name))
    for c in ph:
        ph[c].sort()
    starts = {c: [x[0] for x in v] for c, v in ph.items()}
    maxlen = {c: max(x[1] - x[0] for x in v) for c, v in ph.items()}

    def phas_hits(c, s0, e):
        if c not in ph:
            return []
        k = bisect.bisect_left(starts[c], s0 - maxlen[c])
        out = []
        for ps, pe, name in ph[c][k:]:
            if ps >= e:
                break
            if pe > s0:
                out.append(name)
        return out

    cols = ['id', 'chrom', 'start', 'end', 'width', 'placement', 'mutant_label', 'n_groups_testable',
            'n_dependent', 'n_intermediate', 'n_independent', 'median_log2fc', 'groups_tested',
            'phas24', 'phas24_loci', 'n_libraries', 'n_organs', 'organs', 'source_loci']
    rows = []
    for b in blocks:
        v = res.get(b['id'], [])
        n = collections.Counter(call(x) for _, x in v)
        if not v:
            lab = 'not_testable'
        else:
            top = [k for k in ('dependent', 'independent') if 2 * n[k] > len(v)]
            lab = top[0] if top else 'intermediate'
        loci = [x for x in (b['u_loci'] + ';' + b['r_loci']).split(';') if x]
        best = max((sup[l] for l in loci if l in sup), default=(0, 0, ''))
        hits = phas_hits(b['chrom'], int(b['start']) - 1, int(b['end']))
        rows.append(dict(id=b['id'], chrom=b['chrom'], start=b['start'], end=b['end'], width=b['width'],
                         placement=b['placement'], mutant_label=lab, n_groups_testable=len(v),
                         n_dependent=n['dependent'], n_intermediate=n['intermediate'], n_independent=n['independent'],
                         median_log2fc=round(statistics.median(x for _, x in v), 3) if v else 'NA',
                         groups_tested=','.join(g for g, _ in v), phas24='yes' if hits else 'no',
                         phas24_loci=';'.join(hits), n_libraries=best[0], n_organs=best[1], organs=best[2],
                         source_loci=';'.join(loci)))
    with open(a.out + '.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t')
        w.writeheader()
        w.writerows(rows)

    labs = ['dependent', 'intermediate', 'independent', 'not_testable']
    N = len(rows)
    lines = [f'blocks {N}; groups used: {" ".join(groups)}',
             f'rule: testable if wild-type mean >= {a.min_wt}; dependent log2FC <= {a.dependent}, independent > '
             f'{a.independent}; majority of testable groups', '',
             'mutant label: ' + ', '.join(f'{l} {sum(r["mutant_label"] == l for r in rows)} '
                                          f'({sum(r["mutant_label"] == l for r in rows) / N:.1%})' for l in labs), '',
             'placement x mutant label (share of the placement class)']
    for p in ('both', 'u_only', 'r_only'):
        sel = [r for r in rows if r['placement'] == p]
        lines.append(f'  {p:<7} {len(sel):>6}  ' + '  '.join(
            f'{l} {sum(r["mutant_label"] == l for r in sel) / max(1, len(sel)):.1%}' for l in labs))
    ph_rows = [r for r in rows if r['phas24'] == 'yes']
    nph = len({x for r in ph_rows for x in r['phas24_loci'].split(';')})
    nloci = sum(len(v) for v in ph.values())
    lines += ['', f'24-PHAS loci: {nloci}; overlapped by a block: {nph}; blocks overlapping 24-PHAS: {len(ph_rows)} '
                  f'({len(ph_rows) / N:.2%})']
    for name, sel in (('blocks overlapping 24-PHAS', ph_rows), ('other blocks', [r for r in rows if r['phas24'] == 'no'])):
        t = [r for r in sel if r['mutant_label'] != 'not_testable']
        lines.append(f'  {name}: {len(sel)}, testable {len(t)}: ' + ', '.join(
            f'{l} {sum(r["mutant_label"] == l for r in t) / max(1, len(t)):.1%}' for l in labs[:3]))
    open(a.out + '.summary.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
