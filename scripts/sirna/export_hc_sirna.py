#!/usr/bin/env python3
"""Export hc-siRNA loci and blocks (preliminary release) as BED, GFF3 and tables.

Blocks: union of the --mmap u and --mmap r blocks with their labels (hc_sirna_labels.py <sp>.tsv).
Loci:   the cores (hc_sirna_cores.py, both modes) that hold at least one block, merged where they overlap; each
        block belongs to the locus that contains it. A locus is the parent of its blocks in the GFF3.

Outputs in --outdir, prefix <species>_hcsirna_<version>:
  _blocks.bed, _loci.bed   BED6 (0-based start, end exclusive; name = id; score 0; strand '.')
  .gff3                    loci (type hc_siRNA_locus) and blocks (type hc_siRNA_block, Parent = locus); 1-based
  _blocks.tsv, _loci.tsv   all attributes (1-based inclusive coordinates)
Chromosome names are those of the genome FASTA the annotation was made on.

Usage: export_hc_sirna.py --species rice --labels labels/rice.tsv --cores final_v03_h3/rice_u.cores.tsv \
         final_v03_h3/rice_r.cores.tsv --fai genome.fa.fai --version v0 --outdir release
"""
import argparse
import bisect
import collections
import csv
import os


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--species', required=True)
    ap.add_argument('--labels', required=True)
    ap.add_argument('--cores', nargs='+', required=True)
    ap.add_argument('--fai', required=True)
    ap.add_argument('--version', default='v0')
    ap.add_argument('--outdir', required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    pre = os.path.join(a.outdir, f'{a.species}_hcsirna_{a.version}')

    blocks = list(csv.DictReader(open(a.labels), delimiter='\t'))
    # loci = merged cores that hold blocks
    iv = collections.defaultdict(list)
    for path in a.cores:
        for c in csv.DictReader(open(path), delimiter='\t'):
            if int(c['n_blocks']) > 0:
                iv[c['chrom']].append([int(c['core_start']), int(c['core_end'])])
    for b in blocks:  # a merged block may reach past its cores; keep it inside its locus
        iv[b['chrom']].append([int(b['start']), int(b['end'])])
    loci = {}
    for ch, v in iv.items():
        v.sort()
        m = []
        for s, e in v:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        loci[ch] = m
    order = sorted(loci, key=lambda c: (len(c), c))
    lid, starts = {}, {}
    n = 0
    for ch in order:
        starts[ch] = [x[0] for x in loci[ch]]
        for s, e in loci[ch]:
            n += 1
            lid[(ch, s)] = f'{a.species}_hcl_{n:06d}'
    members = collections.defaultdict(list)
    for b in blocks:
        ch, s = b['chrom'], int(b['start'])
        k = bisect.bisect_right(starts[ch], s) - 1
        ls, le = loci[ch][k]
        assert ls <= s and int(b['end']) <= le, b['id']
        b['locus'] = lid[(ch, ls)]
        members[b['locus']].append(b)

    labs = ('dependent', 'intermediate', 'independent', 'not_testable')
    lrows = []
    for ch in order:
        for s, e in loci[ch]:
            i = lid[(ch, s)]
            bs = members[i]
            cnt = collections.Counter(b['mutant_label'] for b in bs)
            t = sum(cnt[x] for x in labs[:3])
            top = [x for x in ('dependent', 'independent') if t and 2 * cnt[x] > t]
            lrows.append(dict(id=i, chrom=ch, start=s, end=e, width=e - s + 1, n_blocks=len(bs),
                              mutant_label=(top[0] if top else 'intermediate') if t else 'not_testable',
                              n_blocks_dependent=cnt['dependent'], n_blocks_intermediate=cnt['intermediate'],
                              n_blocks_independent=cnt['independent'], n_blocks_not_testable=cnt['not_testable'],
                              placement=','.join(sorted({b['placement'] for b in bs})),
                              phas24='yes' if any(b['phas24'] == 'yes' for b in bs) else 'no',
                              phas24_loci=';'.join(sorted({x for b in bs for x in b['phas24_loci'].split(';') if x})),
                              n_libraries=max(int(b['n_libraries']) for b in bs),
                              n_organs=max(int(b['n_organs']) for b in bs),
                              blocks=';'.join(b['id'] for b in bs)))

    bcols = ['id', 'locus', 'chrom', 'start', 'end', 'width', 'placement', 'mutant_label', 'n_groups_testable',
             'n_dependent', 'n_intermediate', 'n_independent', 'median_log2fc', 'groups_tested', 'phas24',
             'phas24_loci', 'n_libraries', 'n_organs', 'organs', 'source_loci']
    with open(pre + '_blocks.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, bcols, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(blocks)
    lcols = list(lrows[0])
    with open(pre + '_loci.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, lcols, delimiter='\t')
        w.writeheader()
        w.writerows(lrows)
    for name, rows in (('_blocks.bed', blocks), ('_loci.bed', lrows)):
        with open(pre + name, 'w') as fh:
            for r in rows:
                fh.write(f"{r['chrom']}\t{int(r['start']) - 1}\t{r['end']}\t{r['id']}\t0\t.\n")
    sizes = {l.split('\t')[0]: l.split('\t')[1] for l in open(a.fai)}
    by_locus = collections.defaultdict(list)
    for b in blocks:
        by_locus[b['locus']].append(b)
    esc = lambda v: str(v).replace(';', ',').replace('=', ':') if v != '' else 'NA'
    with open(pre + '.gff3', 'w') as fh:
        fh.write('##gff-version 3\n')
        fh.write(f'# {a.species} 24-nt hc-siRNA loci and blocks, release {a.version}: PRELIMINARY. '
                 'Pol IV/RDR2 mutant labels from public mutant vs wild-type small-RNA libraries.\n')
        for ch in order:
            fh.write(f'##sequence-region {ch} 1 {sizes[ch]}\n')
        for r in lrows:
            attrs = [f"ID={r['id']}", f"mutant_label={r['mutant_label']}", f"n_blocks={r['n_blocks']}",
                     f"placement={esc(r['placement'])}", f"phas24={r['phas24']}",
                     f"n_libraries={r['n_libraries']}", f"n_organs={r['n_organs']}"]
            fh.write(f"{r['chrom']}\thc_sirna_v2\thc_siRNA_locus\t{r['start']}\t{r['end']}\t.\t.\t.\t{';'.join(attrs)}\n")
            for b in by_locus[r['id']]:
                attrs = [f"ID={b['id']}", f"Parent={r['id']}", f"mutant_label={b['mutant_label']}",
                         f"n_groups_testable={b['n_groups_testable']}", f"median_log2fc={b['median_log2fc']}",
                         f"placement={b['placement']}", f"phas24={b['phas24']}",
                         f"n_libraries={b['n_libraries']}", f"n_organs={b['n_organs']}"]
                fh.write(f"{b['chrom']}\thc_sirna_v2\thc_siRNA_block\t{b['start']}\t{b['end']}\t.\t.\t.\t{';'.join(attrs)}\n")
    c = collections.Counter(r['mutant_label'] for r in lrows)
    print(f'{a.species}: {len(lrows)} loci ({", ".join(f"{k} {c[k]}" for k in labs)}), {len(blocks)} blocks -> {pre}.*')


if __name__ == '__main__':
    main()
