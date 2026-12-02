#!/usr/bin/env python3
"""Compare two hc-siRNA candidate tables (hc_sirna_candidates.py output), e.g. ShortStack --mmap u vs --mmap r.

Added 2026-12-02. Reports, for sets A and B: cluster number and Mb; base-pair intersection and Jaccard of the merged
intervals; clusters of each set that overlap no cluster of the other (count and Mb); and, for clusters that overlap,
the median length and supporting-library counts in each set.

Usage: compare_cluster_sets.py A.tsv B.tsv --labels u r --out comparison
Writes <out>.txt (summary) and <out>.only_A.tsv / <out>.only_B.tsv (clusters without a counterpart).
"""
import argparse
import bisect
import collections
import csv
import statistics


def load(path):
    rows = list(csv.DictReader(open(path), delimiter='\t'))
    by = collections.defaultdict(list)
    for r in rows:
        by[r['chrom']].append((int(r['start']), int(r['end']), r))
    for v in by.values():
        v.sort(key=lambda x: x[0])
    return rows, by


def merged(by):
    out = {}
    for c, v in by.items():
        m = []
        for s, e, _ in v:
            if m and s <= m[-1][1] + 1:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out


def inter_bp(ma, mb):
    tot = 0
    for c in ma.keys() & mb.keys():
        a, b, i, j = ma[c], mb[c], 0, 0
        while i < len(a) and j < len(b):
            lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
            if lo <= hi:
                tot += hi - lo + 1
            if a[i][1] < b[j][1]:
                i += 1
            else:
                j += 1
    return tot


def has_overlap(m, c, s, e):
    v = m.get(c)
    if not v:
        return False
    k = bisect.bisect_right([x[0] for x in v], e) - 1
    return k >= 0 and v[k][1] >= s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('a')
    ap.add_argument('b')
    ap.add_argument('--labels', nargs=2, default=['A', 'B'])
    ap.add_argument('--out', required=True)
    x = ap.parse_args()
    la, lb = x.labels
    ra, ba = load(x.a)
    rb, bb = load(x.b)
    ma, mb = merged(ba), merged(bb)
    bpa = sum(e - s + 1 for v in ma.values() for s, e in v)
    bpb = sum(e - s + 1 for v in mb.values() for s, e in v)
    ib = inter_bp(ma, mb)
    only_a = [r for c, v in ba.items() for s, e, r in v if not has_overlap(mb, c, s, e)]
    only_b = [r for c, v in bb.items() for s, e, r in v if not has_overlap(ma, c, s, e)]
    shared_a = [r for c, v in ba.items() for s, e, r in v if has_overlap(mb, c, s, e)]
    shared_b = [r for c, v in bb.items() for s, e, r in v if has_overlap(ma, c, s, e)]
    med = lambda rows, k: statistics.median(float(r[k]) for r in rows) if rows else 0  # noqa: E731
    mb_ = lambda rows: sum(int(r['length']) for r in rows) / 1e6  # noqa: E731
    lines = [
        f'{la}: {len(ra)} clusters, {bpa / 1e6:.2f} Mb   {lb}: {len(rb)} clusters, {bpb / 1e6:.2f} Mb',
        f'bp intersection {ib / 1e6:.2f} Mb; Jaccard {ib / (bpa + bpb - ib):.3f}; '
        f'{ib / bpa:.1%} of {la} bp and {ib / bpb:.1%} of {lb} bp shared',
        f'clusters only in {la}: {len(only_a)} ({mb_(only_a):.2f} Mb, {len(only_a) / len(ra):.1%}); '
        f'only in {lb}: {len(only_b)} ({mb_(only_b):.2f} Mb, {len(only_b) / len(rb):.1%})',
        f'overlapping clusters: median length {la} {med(shared_a, "length"):.0f} / {lb} {med(shared_b, "length"):.0f} nt; '
        f'median supporting libraries {la} {med(shared_a, "n_libraries"):.0f} / {lb} {med(shared_b, "n_libraries"):.0f}',
        f'clusters only in one set: median supporting libraries {la} {med(only_a, "n_libraries"):.0f} / '
        f'{lb} {med(only_b, "n_libraries"):.0f}; median reads {la} {med(only_a, "reads"):.0f} / {lb} {med(only_b, "reads"):.0f}',
    ]
    open(x.out + '.txt', 'w').write('\n'.join(lines) + '\n')
    for tag, rows in (('only_' + la, only_a), ('only_' + lb, only_b)):
        if rows:
            with open(f'{x.out}.{tag}.tsv', 'w', newline='') as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t')
                w.writeheader()
                w.writerows(rows)
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
