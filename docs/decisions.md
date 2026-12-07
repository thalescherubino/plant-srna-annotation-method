# Decision log

Decisions made while extending the method beyond maize B73v5. Each entry gives the date, the decision and the reason. Later entries supersede earlier ones where they conflict. Historical B73v5 v1 provenance is not rewritten.

## 2026-11-05

| Decision | Reason |
|---|---|
| Validate B73v5 v1 against the local genome feature by feature, using IDs, not only by interval. | An interval match does not prove that a feature carries its own assigned sequence. All 87,606 features passed (see `case_studies/b73v5/validation_2026-11-05.md`). |
| Treat the phasiRNA FASTA and GFF `Name` as **reference-forward**, including minus-strand features; do not edit strands. | Phasis stores the SAM `SEQ` field verbatim (verified in source at commit `00fb8c0`); all 58,123 phasiRNA children match reference-forward. |
| Remove tRNA introns from the mature CCA-aware quantification FASTA; keep them in the GFF3 and the genomic tRNA FASTA. | Mature tRNAs are spliced, so the v1 CCA-aware FASTA could not capture reads crossing the exon–exon junction. Low-score intron calls (13 features) are held for review. |
| Do not allow within-species mismatches to mature miRNAs; revisit cross-species tolerance later. | The 38 exploratory B73 products that differ by 1–2 nt from their locus are source-vs-genome allele artefacts, not paralog variation. |
| Annotate each species on the PlantCAD2 genome FASTAs, even when a newer assembly exists. | The annotations are evaluation truth for PlantCAD2. New genomes are a later phase. |
| Analyse polyploids (e.g. *Coffea arabica*) per subgenome, later. | Homeolog multimapping confounds exact-match evidence. |
| Use miRador as a Python 3.12 port; use conda-forge and bioconda only. Published on 2026-11-10 with the original authors' agreement as [thalescherubino/miRador `python312-port`](https://github.com/thalescherubino/miRador/tree/python312-port), pull request [rkweku/miRador#21](https://github.com/rkweku/miRador/pull/21). | Upstream pins Python 3.7 and Anaconda `defaults`. The port reproduces upstream test outputs byte-for-byte (`docs/setup.md`). |

## 2026-11-06

| Decision | Reason |
|---|---|
| Next species: rice (Nipponbare), then tomato (Heinz 1706), sequentially. | Rice has the best combination of genome and processed public sRNA data. Tomato replaced grapevine; exact genotype matching of libraries is not required. |
| Phasis alone performs *PHAS* analysis, with `-mismat 0`. ShortStack 4 is used for *MIR* prediction and to report how its clusters overlap *PHAS*-like loci; those are reported but not used in later steps. | ShortStack 4 has no phasing analysis. Whether *PHAS*-like and non-*MIR* clusters are untranslated transcripts or degradation products is decided later. |
| Do not use published *PHAS* catalogs as references. | Only loci called and reviewed in the study are annotated. |
| Do not use PmiREN; miRBase (v23.1 at time of use) is the miRNA comparison source. | Consistent with B73v5, which used only miRBase v23, miRScore study S4 predictions and an expanded MIR2275 set (verified in the release). |
| Predict miRNA and structural RNAs ourselves; compare with database records afterwards. | Avoids inheriting database gaps and exclusions. |
| Library policy: ≤ 100 libraries, maximum organ diversity, processed GEO files (pre-filtered allowed and flagged), exclude obvious deleterious mutants and non-standard protocols, record exact file layouts. | See `docs/workflow.md` §1. |
| Keep indica libraries in rice despite lower exact-mapping rates; record rates per library and treat low-mapping libraries as weaker evidence. | Indica libraries provide roots and most vegetative tissues. 24-nt exact mapping: indica 70%, unrecorded cultivar 68%, Nipponbare 94%, other japonica 92%. |
| No gene annotation or organelle genomes are added in this round, and organelle-derived sequence is not flagged in libraries. | Scope decision for the first round. |
| **Structural RNAs for every species: genome-wide prediction (tRNAscan-SE plus Rfam structural-subset `cmscan`), then comparison with RNAcentral.** B73v5 is updated to Version 2 accordingly. | An RNAcentral-first workflow misses organelle-derived rRNA insertions. Rice has 75 bacterial-model rRNA hits on nuclear chromosomes; B73v5 v1 has none, by construction. |
| v2 structural rules: Rfam hits covering ≥ 80% of the model are canonical; partial hits are exploratory; organelle-type rRNA is a separate class outside canonical nuclear rRNA and quantification FASTAs; RNAcentral-only placements stay canonical, flagged; B73v5 v2 absorbs the tRNA spliced patch, with 13 low-score tRNAs held. | See `docs/workflow.md` (structural RNA). |
| Second round (later): sirenRNAs, unknown transcribed regions, degradation-product discrimination. Keep per-locus size, strand, 5′-nucleotide and overlap features now. | Planned research directions, including a possible link between cultivar 24-nt source divergence and maternal-sRNA hybrid-compatibility models. Not acted on yet. |

## 2026-11-07

| Decision | Reason |
|---|---|
| Run every Phasis analysis for a species (21/24 nt, individual/pooled) in **one run directory**, serially, with a distinct `--outdir` per analysis. | Phasis reuses the genome index, processed libraries and its `phasis.mem` cache within a run directory; the index is large and slow to build. Running several analyses in one directory at once is unsafe, but Phasis is expensive enough that it should not be run in parallel anyway. Supersedes the earlier one-directory-per-run setup used for rice. |
| miRScore 0.3.7 in plant mode validates every miRNA set on the same libraries: ShortStack 4 de novo, miRador, and miRBase entries. miRBase is a tested set, not a positive control. `-rescue` is always on. | miRBase may contain false positives. Rescue recovers true MIRNAs whose annotated duplex is not the dominant one. |
| miRScore hairpins for predictor sets: miR/star duplex span ± 20 nt, capped so no hairpin exceeds 300 nt. miRBase hairpins are kept as deposited; those whose mature sits at a hairpin end are extended under the same cap. miRBase sets go through `hairpinHelper` first. | miRScore's plant mode fails precursors over 300 nt, and precision depends on the hairpin span, so both predictors get the same rule. miRScore exits 0 without results when a hairpin has no name-matched mature (miRBase `.1`/`.2` isoforms). |
| miRScore libraries are expanded tag counts in **uncompressed** FASTA. Large sets may be split into hairpin chunks run in parallel and then merged. | miRScore 0.3.7 maps every `.gz` input as FASTQ. Each hairpin is scored independently and bowtie `-a` reports every alignment, so chunking does not change results. |
| The current method is "Version 2" of the workflow. Version 1 is the maize B73v5 build from the Meyers lab; maize will be redone with Version 2. | Naming for presentations and the record. |
| Run `phasis-compare` on the pooled and individual runs for each phase; the combined output is the final *PHAS* set (default `--prefer auto`, which keeps the non-pooled record for shared loci). | Phasis docs, "Combine Completed Runs". Rice 21-*PHAS*: 273 pooled + 1,000 individual → 1,011 loci (808 shared, 192 individual-only, 11 pooled-only). |
| Rename the organelle class to **organelle-type ncRNAs** (bacterial-like rRNAs and tRNAs). Whether a genome includes organelle contigs varies, so it is never assumed. | Organelle-type sequences can be genuine organelle genes (when organelle contigs are in the assembly) or nuclear copies of organelle DNA (NUPT/NUMT). Organelles also have their own tRNAs, so the class is not limited to rRNA. |
| All annotation sets (canonical, exploratory, organelle-type) are truth sets for validating PlantCAD2; none is treated as lesser. "Quantification set" is no longer the goal. | The project goal changed from quantification to model validation. |

## 2026-11-09

| Decision | Reason |
|---|---|
| Tomato (Heinz 1706 PlantCAD2 genome) runs on cbsubl01 under its own `/workdir/thc47`; rice and maize data stay on cbsubl02. Handoffs, rules, tools, small resources and copies of final results go to the shared `/home/thc47/srna_annotation_shared/`. | cbsubl02 is reserved for GPU work. `/home` is shared by all servers; `/workdir` is local to each. |
| Rice miRador discovery ran on the earlier library set (`selected_rice_v1`), which contains two byte-identical re-deposits (GSM3030846/47) and lacks GSM2049384 and GSM2253121; miRScore scored all sets on the final set. The queue for later species refuses to start miRador unless its ini points at the frozen set. | Found while preparing the tomato handoff. Rerunning rice miRador on the final set (about 1 h) is optional. |
| Keep the pooled 24-nt Phasis run (tomato and later species). After it finishes, show the user the strict and exact Howell score distributions (pooled-only vs loci also found per library) so they choose the cut-off; nothing is filtered before that. | User decision. Rice evidence: strict Howell separates pooled-only loci from loci also found per library (AUC 0.90). |
| 32 cores approved on cbsubl01 too (one heavy job at a time). | User decision. |
| **Tomato libraries come from raw SRA**, all through one pipeline (`scripts/libraries/sra_inventory.py`, `sra_to_tagcount.py`): download read 1, choose the trimming per library from evidence, keep 18–34 nt, collapse to tag counts. | Processed GEO files were insufficient (21 read-level samples: 14 root, 7 leaf). SRA holds 1,041 tomato miRNA-Seq/ncRNA-Seq experiments from 108 studies. |
| Trimming per library: candidate 3′ adapters (known kits or a de novo k-mer) × extra 5′ cuts (0–4 nt, inline-prefix length) × extra 3′ cuts (0–4 nt). Start from no extra cut; accept a further cut only when exact genome-mapped 18–34-nt reads at least double (JUMP = 2.0); take the smallest cut within 10% of the best (NEAR = 0.90). *Recalibrated the same day:* the first rule (≥ 20% rise, within 3%) cut one or two 3′ bases in 17 libraries whose gain was only 1.20–1.41× (3′ untemplated additions), turning their 24-nt peak into a false 23-nt peak; over all 140 tomato candidates the gain is bimodal (1.20–1.41× tailing vs 2.96–4.1× for a fixed extra 3′ base, > 1000× for 4N ends). The 30 affected libraries were re-trimmed from their saved evaluations; old outputs are kept in `libraries/sra/tag/superseded_rule_v1/`. Flag libraries without 21/22- or 23/24-nt peaks, with low mapping or few reads. | The user warned about kit artefacts (extra 5′ bases, barcodes, UMIs, random 4N ends, poly-A). Scoring by maximum mapping alone over-trims: a one-base cut always rescues reads with 3′ untemplated additions, which shifts the true 21/24-nt peaks (tested on SRX3793170 and ERX1066761). |
| **Only small-RNA-seq libraries, never RNA-seq.** Even within SRA miRNA-Seq/ncRNA-Seq strategies, exclude lncRNA, circRNA, whole-transcriptome, dual RNA-seq, degradome, oligo-dT and rRNA-depleted libraries, and long reads (≥ 100 nt) or ncRNA-Seq without small-RNA wording. Text is judged per experiment, because some studies mix small- and long-RNA libraries. After trimming, a library must show a small-RNA size profile. | User instruction. 102 of the 1,041 tomato experiments were long-RNA libraries under small-RNA strategy labels. |
| Tomato library set `selected_tomato_v1` approved by the user: 100 SRA libraries (1,571 M reads, 29 studies, 11 organ groups incl. 4 `unknown_tissue`), Heinz 1706 20 / other cultivars 65 / unstated 15. Treated libraries (7: viroid, virus, P. infestans, mycorrhiza) and unknown-tissue libraries are kept. Two ERP005728 "M82 revertant" libraries are excluded (unclear genotype). | User decision. Untreated libraries are ranked first; viral reads do not map exactly to the genome. |
| Tomato libraries with lower exact mapping are kept (18–30 nt: median 88.5%; six at 41–62%: SRX833695, SRX19368029, SRX12844248, SRX833693, SRX12844247, ERX459075). | User decision 2026-11-09. All passed the hard QC (≥ 30% exact mapping of 20–24-nt reads); unmapped reads are ignored by ShortStack and Phasis. |
| miRador is run unsplit on all libraries at 32 threads. | Rice took 1.1 h; splitting the library set could change which candidates pass (read support is judged across libraries), for a small time gain in a multi-day queue. |
| Library curation and selection are species-configurable (`scripts/libraries/species_profiles.py`, `--species rice\|tomato`). | Rice outputs are byte-identical with the refactored scripts (checked on the full rice inventory). |

## 2026-11-11

| Decision | Reason |
|---|---|
| miRBase hairpins whose mature or star sits at a hairpin end, and that cannot be found exactly in the reference genome (so they cannot be extended), are **dropped** from the miRScore miRBase set together with their matures. Each is logged in `not_scorable.tsv` (`scripts/mirna/build_mirscore_inputs.py`). The remaining hairpins are scored as deposited. Tomato: 5 of 112 dropped (sly-MIR156b, 156c, 159, 162, 319a); BLAST shows 1–4 mismatches or a 1-nt gap against PlantCAD2 (156c has no strong hit). | miRScore needs a 3′ overhang to score a duplex, and it stops the whole run when a mature starts at hairpin position 1. These entries differ slightly from the reference assembly. The user preferred dropping and logging them over substituting the genome copy. |
| If `hairpinHelper` writes no adjusted file (no `.1`/`.2` isoform matures, as in tomato), the original miRBase hairpins are used. | hairpinHelper only writes `miRScore_adjusted_hairpins.fa` when a hairpin needs new entries. |

## 2026-11-12

| Decision | Reason |
|---|---|
| Library number: **at least 100 per species** where available (a minimum to aim for, not a cap), maximizing organ and tissue diversity. `select_libraries.py --max` keeps default 100 and warns below 100. Rice and tomato used exactly 100. | User guidance while writing the skill. More libraries add tissue-specific evidence; compute grows with library count. |
| **In-house or unpublished libraries** may be combined with public ones, starting from raw read-1 FASTQ through the same trimming and QC (`sra_to_tagcount.py --fastq`). | Fills tissues missing from public data; identical processing keeps libraries comparable. |
| Compute guideline: about 32 cores per 100 libraries for heavy steps; Phasis documented as 2.8.x-2.9.x while it is being optimized (exact version and commit recorded per run). | Guidelines for other groups using the skill, not requirements. |
| Skill: `skills/plant-srna-annotation/` (SKILL.md map, step guides, glossary, outputs guide, pitfalls, vector workflow figure). Internal links only; written for bioinformaticians, biologists and AI agents. | Sharing the method with the Cornell CoPAIR group. |

## 2026-12-01

| Decision | Reason |
|---|---|
| Next siRNA scope: **24-nt hc-siRNA loci only** (rice, maize, tomato). Candidates are 24-nt-dominant small-RNA clusters; overlaps are labelled, not deleted, and the hc-siRNA set excludes them by rule. Overlap with 24-*PHAS* applies to every species; overlap with *MIR* loci applies only where a miRScore-supported *MIR* set from this pipeline exists (rice, tomato; not maize yet). The 24-*PHAS* overlap waits for the full Phasis runs in progress on rice and tomato. | User decision; the maize *MIR* annotation is not trusted until scored by this pipeline. |
| hc-siRNA read mapping may use **up to 2 mismatches** (only when no better alignment exists: Bowtie `--best --strata`); multimapping reads are placed **at random among their best positions** (ShortStack `--mmap r` behaviour), then the alignments are passed to ShortStack with `--bamfile`. Exact matching stays the rule for Phasis and miRScore. ShortStack 4.1.2 has no mismatch option (it runs `bowtie -v 1 -k 20 --best --strata`), so earlier ShortStack runs used 1 mismatch. | User decision: 24-nt siRNAs come from fast-evolving repeats, and libraries from non-reference genotypes lose many reads under exact matching. Random placement was chosen for simplicity; it spreads repeat reads across copies. |
| Pol IV/RDR2-pathway mutant libraries (e.g. *nrpd1*, *rdr2*, maize *mop1*) may be used **only as validation** of hc-siRNA loci (loss of 24-nt reads), never as annotation evidence. | User decision. Mutants stay excluded from the annotation library sets. |
| Maize Version 2 libraries: the 37 public GEO libraries of Version 1 (GSM1262524-54 subset, GSM3752443-56 subset, GSM8046414-17) are candidates, not fixed members; the 12 unpublished spatial anther libraries are not used. Select at least 100 public libraries maximizing organ diversity, replacing anther libraries wherever more diverse libraries exist. | User decision. The Version 1 set is almost entirely anther. |

## 2026-12-02

| Decision | Reason |
|---|---|
| Maize library set `selected_maize_v1` (100 SRA libraries, all B73, 8 organ groups) approved after review. Dropped: every library without tissue metadata (29 in the inventory, 6 had been selected) and 4 with a main size peak outside 21/22/24 nt (SRX26428333/34, SRX971677, SRX15588930); spares replaced them. Libraries with low 5′U at 21 nt (51) are kept. | User decision. Tissue identity is needed for organ diversity; unusual peaks suggest over-trimming or degradation. Maize 21-nt pools are rich in phasiRNAs, so low 5′U is not a reason to drop. |
| hc-siRNA revision (user, 2026-12-02): **no *MIR*-overlap rule for any species** (the *MIR* annotations are not trusted enough yet); only 24-*PHAS* overlaps are labelled. **Keep ShortStack's built-in alignment (1 mismatch)**, which replaces the 2-mismatch plan; this also keeps ShortStack's default multimapper placement (`--mmap u`), so the existing rice (`selected_rice_v2`) and tomato (`selected_tomato_v1`) ShortStack runs are reused. Candidates: `scripts/sirna/hc_sirna_candidates.py`. | Simpler, and ShortStack's 1-mismatch default is a deliberate design choice. |

## 2026-12-03

| Decision | Reason |
|---|---|
| hc-siRNA blocks: **valley fraction 0.3** (`hc_sirna_cores.py --valley-frac 0.3`): a stretch of ≥ 50 nt where the 25-nt running mean of 24-nt coverage stays below 30% of the lower flanking peak separates two blocks; each block is then trimmed at 10% of its own maximum. Cores: summed-RPM depth ≥ 0.5, gaps < 50 nt joined. 0.2 is the fallback if 0.3 proves too aggressive. | User decision after comparing 0.2 and 0.3 on rice, tomato and maize (both `--mmap` modes): 0.3 separates the visible peaks better; median block width 59-143 nt; long cores are mostly composites of 3-5 blocks. |
| hc-siRNA blocks: **minimum block height 3 summed RPM**, absolute only (a block is kept if its unsmoothed peak of 24-nt coverage, summed over libraries in reads per million, is ≥ 3); no relative-to-core floor. Cores left without a block are dropped. | User decision. Block peaks are bimodal in rice, tomato and maize, with the valley between background and real blocks at 2-5 summed RPM. A floor of 3 removes 7-15% of blocks but only 0.02-0.10% of the signal and empties no ShortStack cluster; 5 starts removing whole tomato clusters. A relative floor would drop real blocks next to strong peaks. |
| hc-siRNA order of work: **validate blocks with Pol IV/RDR2-pathway mutant small-RNA libraries (vs matched wild type) before comparing with 24-*PHAS* loci**. | User decision. The mutant test shows which blocks are Pol IV/RDR2-dependent; the *PHAS* comparison then starts from validated evidence. |
| hc-siRNA placement: **union of the two ShortStack placement modes** (`--mmap u` and `--mmap r`). Blocks are built separately in each mode with the same rules (DicerCall 24, cores ≥ 0.5 summed RPM, valley 0.3, minimum block height 3); a block from one mode that overlaps a block from the other mode (≥ 1 nt) is merged with it and labelled `both`; the others are kept and labelled `u_only` or `r_only`. | User decision (2026-12-04, sprint plan comment). The modes agree on 67-80% of clusters (Jaccard); the clusters found by only one mode are placement-dependent but are kept when they pass the other cut-offs, and the label lets later steps use or exclude them. |

## 2026-12-07

| Decision | Reason |
|---|---|
| Pol IV/RDR2 mutant check, normalization: mutant and wild-type libraries are scaled by the **median of per-family ratios of a conserved 21-nt miRNA panel** (miR156, 159, 160, 164, 166, 167, 168, 171, 172, 319, 390, 396; exact matches to the 20-22-nt miRBase 23.1 sequences of these families, pooled over rice, tomato and maize; a family is used only if it has enough reads in both libraries). Second normalization: median of ratios over 21-nt reads / non-24-nt clusters. Reads per million is reported only as a reference. **No spike-ins** (user: most public studies have none). 24-nt long miRNAs (DCL3-made) and nutrient-responsive (miR395, 397, 398, 399, 408) or reproductive-only (miR2118, 2275) families are not used. | Most 24-nt reads disappear in these mutants, so reads per million inflates every remaining read and hides the loss. Canonical miRNAs are Pol II/DCL1 products outside the pathway; a median over many families resists a single family changing with the mutant's phenotype. miRBase is used here only for mature sequences of deeply conserved families, not as a positive control; maize miR319 has no 20-22-nt entry in miRBase 23.1, hence the pooled panel. |

## Planned improvements (not yet implemented)

| Topic | Plan |
|---|---|
| RNAcentral comparison | The current exact, full-length matching is too strict across varieties: a cultivar may carry SNPs or indels in a conserved ncRNA. Replace it with near-identical alignment (identity and coverage thresholds) that reports the differences. Variant analysis comes later. |
| Organelle-type tRNAs | When organelle contigs are present, run tRNAscan-SE in organellar mode on them. For nuclear tRNAs, flag organelle-type (bacterial-like) candidates by best match to organelle tRNAs. |
| hc-siRNA loci | ShortStack 4 gives a DicerCall, not an hc-siRNA label. Treat 24-nt-dominant clusters as candidate heterochromatic siRNA loci, as studies usually do (e.g. Lunardon et al. 2020, Genome Res, 47 plants grouped by dominant size). Support each call with overlap with transposons and repeats, a 5′-A bias, and DNA methylation at the locus (PacBio methylation data). |
| Degradation fragments vs bona fide loci | First candidates are ShortStack DicerCall "N" clusters (broad, non-Dicer read-size spread). Add read-size distribution shape, strand bias and 5′-nucleotide profiles as evidence. |
| PHAS counting unit | A Phasis GFF entry can contain several phased "exons" (main and secondary window units, often nearby PHAS loci). Report both GFF loci and phased sub-loci, and define phasiRNAs explicitly (register classes, main vs secondary units) before comparing with the literature. Rice first estimate: 21-PHAS 1,011 GFF loci vs 1,535 (main units) to 1,667 (main + secondary) sub-loci; 24-PHAS 3,972 vs 3,992 to 6,973. |
| Pooled 24-nt Phasis | In rice, pooling about 100 libraries gave 3,756 extra 24-PHAS loci (median 19 kb; the combined set spans 95.5 Mb, about a quarter of the genome). Plots show dense 24-nt hc-siRNA clusters with only short phased stretches. Decided 2026-11-09: keep the run; the user chooses a Howell cut-off from the score distributions (see the 2026-11-09 decisions). |
| Compute planning | About 2.5 days per species on bl02 at 32 cores (rice, 374 Mb). All 11 species take about 25–55 days, depending on genome size (Phasis 24-nt runs dominate) and on how much QC-passed GEO sRNA-seq data exists. |
