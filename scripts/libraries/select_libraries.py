#!/usr/bin/env python3
"""Select N small-RNA libraries for annotation (--max; 100 is the recommended minimum), maximizing organ diversity.

Inputs: annotated GEO samples + format probe (see curate_geo_candidates.py, probe_geo_formats.py).
Rules (2026-11-06 user decisions):
  * target-species sRNA libraries only (--species, rules in species_profiles.py); read-level processed files only (sequence+count, collapsed FASTA, reads, FASTQ);
  * exclude mutants/transgenics and obvious deleterious lines (male-sterile, CMS, TGMS/PTGMS);
    other special lines (NIL, hybrids) are excluded by default and listed;
  * pre-filtered files allowed, flagged;
  * maximize organ diversity: round-robin over organ categories;
  * within an organ: genotype-group rank from the species profile (rice: Nipponbare > other japonica > unknown
    cultivar > indica/aus; tomato: Heinz 1706 > other cultivars > unknown > cerasiforme > interspecific lines);
    wild type > special line; control > treated;
    then series with fewer libraries already chosen; then GSM order (deterministic);
  * at most --per-series libraries from one series; total <= --max.
Writes selection, the ranked eligible pool and the exclusion reasons.
"""
import argparse
import collections
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from species_profiles import PROFILES  # noqa: E402

READ_LEVEL = {'tagcount_seq_count', 'tagcount_count_seq', 'fasta_collapsed', 'fasta_reads', 'fastq'}
NONSTANDARD = re.compile(r'csrna|\[pare\]|(?<![a-z])pare(?![a-z])|degradome|trm-srna|ribo-?z|ribozero|\bip\b|immunoprecip', re.I)
# 2026-12-01 (maize): ribosome profiling and polysome-fraction libraries. Matched on the experiment's own title/source/
# characteristics only, because study-wide protocol text also describes Ribo-seq samples of the same study.
RIBO = re.compile(r'ribo-?seq|ribosome (profiling|footprint)|polysome', re.I)
# Long-RNA libraries mislabelled as miRNA-Seq/ncRNA-Seq (found in tomato SRA, 2026-11-09). Poly(A) alone is NOT a
# long-RNA sign: several small-RNA kits add a poly(A) tail.
LONG_RNA = re.compile(r'lncrna|lincrna|long non-?coding|circ ?rnas?\b|circular rna|ribo-?zero|rrna[- ]deplet|rrna removal|'
                      r'whole[- ]transcriptome|dual rna-?seq|mrna-?seq|degradome', re.I)
LONG_SELECTION = {'oligo-dt', 'inverse rrna', 'inverse rrna selection', 'polya'}
SMALL_WORDS = re.compile(r'small ?rna|srna|mirna|micro ?rna|sirna|phasirna|truseq small|nebnext small|qiaseq mirna|'
                         r'nextflex small|size[- ]?(fraction|select)', re.I)
PREFILTER = re.compile(r'match|mapped|map\b|_map|genome|aligned|clean|filtered|uniq', re.I)


def hard_qc(flags):
    """Hard small-RNA-profile failures from sra_to_tagcount.py flags (other flags are for review only)."""
    f = flags.split(';') if flags else []
    if 'no_21_22_peak' in f and 'no_23_24_peak' in f:
        return 'no_21_22_and_no_23_24_peak'
    for x in f:
        if x.startswith('main_peak_') and int(x[len('main_peak_'):-2]) not in range(20, 26):
            return x
        if x.startswith('low_exact_map_20_24:') and float(x.split(':')[1]) < 0.3:
            return x
    return ''


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--samples', required=True)
    ap.add_argument('--species', default='rice', choices=sorted(PROFILES))
    ap.add_argument('--probe', required=True)
    ap.add_argument('--overrides', help='TSV gsm<TAB>field<TAB>value manual corrections (organ, subspecies, exclude)')
    ap.add_argument('--stats', help='library_stats.tsv from inspect_and_standardize_libraries.py (full-file checks)')
    ap.add_argument('--min-reads', type=float, default=1e6)
    ap.add_argument('--allow-special-lines', action='store_true',
                    help='keep non-deleterious special lines (NIL, introgression, F1) ranked after wild type')
    ap.add_argument('--max', type=int, default=100,
                    help='number of libraries to select. Guidance (2026-11-12): treat 100 as a minimum to aim for, not a '
                         'cap; select more when diverse eligible libraries exist (compute grows with library count)')
    ap.add_argument('--per-series', type=int, default=12)
    ap.add_argument('--out-prefix', required=True)
    a = ap.parse_args()
    prof = PROFILES[a.species]
    DELETERIOUS_LINE, SUB_RANK = prof['deleterious'], prof['rank']

    probe = collections.defaultdict(list)
    for p in csv.DictReader(open(a.probe), delimiter='\t'):
        probe[p['gsm']].append(p)
    overrides = collections.defaultdict(dict)
    if a.overrides:
        for o in csv.DictReader(open(a.overrides), delimiter='\t'):
            overrides[o['gsm']][o['field']] = o['value']

    stats = {s['gsm']: s for s in csv.DictReader(open(a.stats), delimiter='\t')} if a.stats else {}
    pool, excluded = [], []
    seen_gsm = {}
    for r in csv.DictReader(open(a.samples), delimiter='\t'):
        for k, v in overrides.get(r['gsm'], {}).items():
            r[k] = v
        reason = None
        text = ' '.join([r['title'], r['source'], r['characteristics']])
        kit_text = ' '.join([r.get('design', ''), r.get('protocol', '')])  # SRA design/protocol (empty for GEO)
        if r['subspecies'] == 'non_target':
            reason = 'not_' + prof['target']
        elif r['srna_library'] != 'yes':
            reason = 'not_small_rna_library'
        elif r.get('exclude'):
            reason = 'manual:' + r['exclude']
        elif r.get('runs') is not None and r.get('library_selection', '').lower() in LONG_SELECTION:
            reason = 'long_rna_library:' + r['library_selection']
        elif r.get('runs') is not None and LONG_RNA.search(text + ' ' + kit_text) and not (
                SMALL_WORDS.search(text + ' ' + kit_text) and r.get('avg_len') and float(r['avg_len']) <= 60):
            # experiment-level text only: some studies mix small-RNA and long-RNA libraries
            reason = 'long_rna_library:' + LONG_RNA.search(text + ' ' + kit_text).group(0)
        elif r.get('runs') is not None and r.get('avg_len') and float(r['avg_len']) >= 100 and not SMALL_WORDS.search(
                text + ' ' + kit_text + ' ' + r.get('study_title', '')):
            reason = f"long_reads_without_small_rna_evidence:{r['avg_len']}"
        elif r.get('runs') is not None and r.get('library_strategy') == 'ncRNA-Seq' and not SMALL_WORDS.search(
                text + ' ' + kit_text + ' ' + r.get('study_title', '')):
            reason = 'ncrna_seq_without_small_rna_evidence'
        elif RIBO.search(text):
            reason = 'nonstandard_library:' + RIBO.search(text).group(0)
        elif NONSTANDARD.search(text + ' ' + kit_text + ' ' + r.get('library_selection', '')):
            reason = 'nonstandard_library:' + NONSTANDARD.search(text + ' ' + kit_text + ' ' + r.get('library_selection', '')).group(0)
        elif r['gsm'] in seen_gsm:
            reason = 'duplicate_gsm_in_superseries:' + seen_gsm[r['gsm']]
        elif r['genotype_class'] == 'mutant_or_transgenic':
            reason = 'mutant_or_transgenic:' + r['genotype_evidence']
        elif DELETERIOUS_LINE.search(text):
            reason = 'deleterious_line:' + DELETERIOUS_LINE.search(text).group(0)
        elif r['genotype_class'] == 'other_line' and not a.allow_special_lines:
            reason = 'special_line:' + r['genotype_evidence']
        else:
            files = [p for p in probe.get(r['gsm'], []) if p['format'] in READ_LEVEL]
            if not files:
                fmts = ','.join(sorted({p['format'] for p in probe.get(r['gsm'], [])})) or 'no_probed_file'
                reason = 'no_read_level_file:' + fmts
            else:
                best = sorted(files, key=lambda p: list(READ_LEVEL).index(p['format']) if False else
                              ['tagcount_seq_count', 'tagcount_count_seq', 'fasta_collapsed', 'fasta_reads', 'fastq'].index(p['format']))[0]
                r['selected_file'] = best['file']
                r['file_format'] = best['format']
                r['prefiltered_flag'] = 'yes' if PREFILTER.search(best['file']) else 'unknown'
                r['length_range_probe'] = f"{best['min_len']}-{best['max_len']}"
                s = stats.get(r['gsm'])
                if a.stats and s is None:
                    reason = 'not_inspected'
                elif s is not None and s['integer_counts'] != 'True':
                    reason = 'non_integer_counts(normalized_values)'
                elif s is not None and not s['tagcount_file']:
                    reason = 'no_standard_tagcount_written'
                elif s is not None and float(s['kept_reads']) < a.min_reads:
                    reason = f"low_depth:{s['kept_reads']}"
                elif s is not None and (int(s['min_len']) > 20 or int(s['max_len']) < 24):
                    reason = f"length_truncated:{s['min_len']}-{s['max_len']}"
                elif s is not None and float(s['frac_18_30']) < 0.5:
                    reason = f"few_18_30nt_reads:{s['frac_18_30']}"
                elif s is not None and s.get('flags') is not None and hard_qc(s['flags']):
                    reason = 'not_small_rna_profile:' + hard_qc(s['flags'])
                else:
                    if s is not None:
                        r['file_format'] = s['layout']
                        r['length_range_probe'] = f"{s['min_len']}-{s['max_len']}"
                        r['kept_reads'] = s['kept_reads']
                        r['tagcount_file'] = s['tagcount_file']
                        r['frac_21'], r['frac_24'] = s['frac_21'], s['frac_24']
                    seen_gsm[r['gsm']] = r['gse']
                    pool.append(r)
                    continue
        r['exclusion_reason'] = reason
        excluded.append(r)

    # identical standardized content deposited under different GSMs: keep the lowest GSM number
    by_content = collections.defaultdict(list)
    for r in pool:
        s = stats.get(r['gsm'])
        if s is not None and s['tagcount_sha256']:
            by_content[s['tagcount_sha256']].append(r)
    for group in by_content.values():
        if len(group) > 1:
            group.sort(key=lambda r: int(r['gsm'][3:]))
            for dup in group[1:]:
                dup['exclusion_reason'] = 'duplicate_content_of:' + group[0]['gsm']
                excluded.append(dup)
                pool.remove(dup)

    def rank(r):
        return (SUB_RANK.get(r['subspecies'], 9), 0 if r['genotype_class'] == 'wild_type' else 1,
                0 if r['treatment_class'] == 'control_or_none' else 1, r['gsm'])

    by_organ = collections.defaultdict(list)
    for r in sorted(pool, key=rank):
        by_organ[r['organ']].append(r)
    organs = sorted(by_organ, key=lambda o: (o == 'unclassified', o))
    chosen, per_series = [], collections.Counter()
    progress = True
    while len(chosen) < a.max and progress:
        progress = False
        for o in organs:
            if len(chosen) >= a.max:
                break
            cands = [r for r in by_organ[o] if per_series[r['gse']] < a.per_series and 'chosen' not in r]
            if not cands:
                continue
            cands.sort(key=lambda r: rank(r)[:3] + (per_series[r['gse']], r['gsm']))
            r = cands[0]
            r['chosen'] = 'yes'
            per_series[r['gse']] += 1
            r['selection_order'] = len(chosen) + 1
            chosen.append(r)
            progress = True

    keep = ['selection_order', 'gse', 'gsm', 'title', 'organ', 'subspecies', 'treatment_class', 'genotype_class',
            'file_format', 'selected_file', 'prefiltered_flag', 'length_range_probe', 'kept_reads', 'frac_21', 'frac_24',
            'tagcount_file', 'source', 'characteristics']
    with open(a.out_prefix + '.selected.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keep, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(chosen)
    with open(a.out_prefix + '.eligible_pool.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keep[1:] + ['chosen'], delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(sorted(pool, key=lambda r: (r['organ'], rank(r))))
    with open(a.out_prefix + '.excluded.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['gse', 'gsm', 'title', 'organ', 'subspecies', 'exclusion_reason'],
                           delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(excluded)

    C = collections.Counter
    print(f'eligible={len(pool)} selected={len(chosen)} excluded={len(excluded)}')
    if len(chosen) < 100:
        print(f'WARNING: only {len(chosen)} libraries selected; at least 100 are recommended. Consider raw SRA '
              'libraries or in-house libraries (sra_to_tagcount.py --fastq) to add tissues.')
    print('eligible by organ:', dict(C(r['organ'] for r in pool)))
    print('selected by organ:', dict(C(r['organ'] for r in chosen)))
    print('selected by subspecies:', dict(C(r['subspecies'] for r in chosen)))
    print('selected by format:', dict(C(r['file_format'] for r in chosen)))
    print('selected series:', len({r['gse'] for r in chosen}), dict(per_series.most_common(8)))
    print('exclusion reasons:', C(r['exclusion_reason'].split(':')[0] for r in excluded).most_common())


if __name__ == '__main__':
    main()
