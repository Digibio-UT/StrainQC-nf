# Long-read support (issue #13): research notes, 2026-11-30

Background research for adding Oxford Nanopore (ONT) and PacBio HiFi input to StrainQC-nf. Sources are at the end. Items marked [U] are not yet verified.

## Recommended tools

| Step | ONT R10.4.1 (first) | PacBio HiFi |
|---|---|---|
| Read QC | NanoPlot, chopper/Filtlong, seqkit stats; Rasusa to downsample | same |
| Alignment | `minimap2 -ax lr:hq` (Q20+ reads); `map-ont` fallback | `minimap2 -ax map-hifi` (or pbmm2) |
| Small variants | **Clair3**: `--haploid_precise` (bacteria), diploid default (yeast), `--include_all_ctgs`, model matched to basecaller (a bacteria fine-tuned R10.4.1 sup model exists) | Clair3 `hifi_revio`/`hifi_sequel2`; DeepVariant `PACBIO` for diploid yeast |
| SVs | **Sniffles2** (`--reference`; `--mosaic` for mixed populations); cuteSV as a cross-check | Sniffles2 / cuteSV; sawfish (also depth CNV) |
| Assembly path (bacteria) | Flye (or Autocycler / Hybracter) → medaka `--bacteria` → `minimap2 -cx asm5` + `paftools.js call` / dnadiff | hifiasm or Flye `--pacbio-hifi` → same comparison |
| Contamination | Kraken2 with an abundance threshold; MASH; consider sourmash gather | same |
| Coverage / CNV | mosdepth, CNVkit on the BAM [U for long reads] | same, or sawfish |

**Evidence for the small-variant callers:** Hall et al. 2024 (eLife 98300) tested 14 bacterial species on ONT R10.4.1.
- With sup basecalling, Clair3 and DeepVariant reached SNP F1 99.99% and indel F1 about 99.5%, better than Illumina/Snippy.
- hac basecalling is close to sup; fast is about 10× worse.
- At least 25× depth is recommended.
- Clair3 needed about 6 minutes and 1.6 GB RAM for 4 Mb at 100×. DeepVariant needed about 38 minutes and 8 GB.

**breseq on long reads:** breseq 0.38+ has `-x/--nanopore`. It is a cheap first path for E. coli and keeps the breseq report. Two limits:
- It calls no indels in homopolymers of 4 bp or more.
- It splits reads into short pieces, which loses structural variants (SVs). The breseq docs point to assembly for SVs.

**Ploidy:** only Clair3 has true haploid modes among the modern callers; medaka is haploid only. Sniffles2, pbsv and DeepVariant assume diploid, so haploid samples need filtering on allele fraction or the DV/DR read counts.

**Alignment calling vs assembly for bacteria:**
- Assembly resolves IS insertions, inversions and duplications, gives exact inserted sequences, and recovers plasmids (relevant to #12).
- But it hides mutations present only in part of the population, and polishing errors can look like mutations.
- Recommendation: run both and reconcile them. For yeast, alignment calling is the primary path.

**Reusable Nextflow parts:** nf-core/modules already has clair3, deepvariant, medaka, sniffles, cutesv, svim, sawfish, minimap2, pbmm2, flye, autocycler, hifiasm, mummer, syri, chopper, filtlong, nanoplot, rasusa, mosdepth, kraken2, mash, sourmash and cnvkit, all with biocontainers images. Useful pipelines to copy wiring from:
- epi2me-labs/wf-bacterial-genomes: Flye + medaka, with haploid variant calling against a reference.
- nf-core/longraredisease: Clair3 + Sniffles/cuteSV/SVIM.

**Main pitfalls:**
- ONT homopolymer indels: use sup or hac reads and flag homopolymer indels in the report.
- Bacterial methylation motifs, such as Dam GATC and Dcm CCWGG, cause errors. Use the medaka bacterial model or the Clair3 bacteria model.
- Caller models must match the basecaller, so the samplesheet should record the basecaller model.
- No published SV benchmark exists for bacteria, so we have to build our own truth set.

**UT HPC (checked 2026-11-30):** minimap2 2.30, samtools, Kraken2 and MASH are available as modules. Clair3, Sniffles2, Flye, medaka, NanoPlot, Filtlong, chopper, Badread and PBSIM are not, so they need a conda env or container.

## Test data (accessions checked in ENA unless marked [U])

1. **Hall et al. 2024 / NanoVarBench:** E. coli ATCC 25922 (not K-12).
   - ONT sup SRR27638398, hac SRR28370668, duplex SRR28370642, Illumina SRR26899128.
   - Truth set on Zenodo 10.5281/zenodo.10867170, 54 MB: `mutreference.fna` with projected variants, `truth.vcf.gz`, and BED files for repetitive regions.
   - Small variants only (under 50 bp), no SVs. Ready to use as is.
2. **MicroBench MG1655 (PRJEB85558):** ERR17025883, PromethION R10.4.1, about 450× (2.08 Gb).
   - No supplied truth, but almost no variants against U00096.3.
   - Use it as the false-positive baseline and as the base for a mutated reference with SVs.
3. **S288C triplet (PRJNA1426933, FCM081):** ONT SRR37344447 (about 700×), HiFi SRR37344462 (about 150×), Illumina SRR37344480.
   - A diploid version, FCM082, also exists.
   - Yeast near-zero-variant control. ONT chemistry is [U].
4. **Gresham lab yeast CNVs (PRJNA1291234):** Revio HiFi, e.g. SRR36559291, with matched Illumina.
   - Real GAP1 amplifications; the paper and CNV tables are [U].
5. **MG1655 vs rpoD D445V (PRJNA922510):** PacBio, e.g. SRR23036721 (mutant) and SRR23036727 (WT).
   - Stated to differ by a single SNV. Whether the reads are HiFi or CLR is [U].

**Other datasets:**
- E. coli antibiotic-ALE clones on ONT: PRJEB86481 (173 MinION clones) and PRJNA931653. The mutation tables are [U].
- Yeast SV catalogs: Yue et al. 2017 (PacBio CLR, PRJEB7245) and ScRAP (142 T2T assemblies).
- Contamination mocks: ZymoBIOMICS on R10.4.1, in PRJEB85558, are large.

## Building our own SV truth set

1. **Real reads mapped to a mutated reference** (the Hall method, extended to SVs). Edit U00096.3 or R64 so that the real reads appear to carry the SVs:
   - delete an existing IS copy, so the sample shows an IS insertion;
   - insert a block, so the sample shows a deletion;
   - collapse a duplicate region, so the sample shows an amplification;
   - inversions work in both directions.

   Real error profiles and repeats are kept.
2. **Simulated reads.**
   - Inject variants with Mutation-Simulator, simuG or VISOR. VISOR handles IS or Ty insertions with target-site duplications.
   - Simulate reads with Badread (`nanopore2023` model is R10.4.1; `pacbio2021`; supports circular genomes) or PBSIM3 (HiFi through CCS).
   - Suggested load per bacterial genome: about 200 SNVs, 50 indels (including homopolymer indels), 6–8 IS insertions, 3–4 deletions of 1–50 kb, 2–3 tandem amplifications and 1–2 inversions.
   - For yeast, also add a Ty1 insertion, a segmental CNV and an aneuploidy.
   - Run at 20×, 50× and 100× coverage.
3. **Scoring:** small variants with rtg vcfeval or vcfdist; SVs with truvari, using about 100 bp position tolerance.

## Sources

- **Benchmark paper:** Hall et al. 2024, https://elifesciences.org/articles/98300 ; https://github.com/mbhall88/NanoVarBench ; https://zenodo.org/records/10867170
- **Aligners and callers:**
  - minimap2: https://github.com/lh3/minimap2
  - Clair3: https://github.com/HKU-BAL/Clair3
  - DeepVariant: https://github.com/google/deepvariant
  - medaka: https://github.com/nanoporetech/medaka
  - breseq: https://breseq.barricklab.org/0.40.1/usage-breseq/
  - Sniffles2: https://github.com/fritzsedlazeck/Sniffles
  - cuteSV: https://github.com/tjiangHIT/cuteSV
  - sawfish: https://github.com/PacificBiosciences/sawfish
- **Assemblers:** Autocycler https://github.com/rrwick/Autocycler ; Hybracter https://github.com/gbouras13/hybracter
- **Pipelines and modules:** https://github.com/epi2me-labs/wf-bacterial-genomes ; https://nf-co.re/longraredisease/ ; https://github.com/nf-core/modules
- **Contamination benchmark:** Portik et al. 2022, https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9749362/
- **Datasets:** MicroBench https://github.com/Kirk3gaard/MicroBench ; ENA projects listed above (https://www.ebi.ac.uk/ena/browser/view/<accession>)
- **Simulation:** Badread https://github.com/rrwick/Badread ; PBSIM3 https://github.com/yukiteruono/pbsim3 ; Mutation-Simulator https://github.com/mkpython3/Mutation-Simulator ; VISOR https://bioconda.github.io/recipes/visor/README.html

## First result: Clair3 on Hall E. coli ATCC 25922 (2026-11-30, UT HPC)

**Setup:**
- Reads: SRR27638398, ONT R10.4.1, dorado sup v4.3.0. We kept the first 620 Mb of the file (about 87x on the chromosome). These reads are short and low quality: N50 1.3 kb, mean Q11.
- Pipeline: `minimap2 -ax lr:hq` against `mutreference.fna`, then Clair3 2.0.6 with `--haploid_precise --include_all_ctgs`, then `rtg vcfeval --squash-ploidy` against `truth.vcf.gz` (4,531 SNPs, 361 indels; 931 of them in repetitive regions).
- Wall time: about 3 minutes per Clair3 run on 8 CPUs.
- This sample was held out from training of the bacteria fine-tuned model (per Clair3's fine-tuning notes), so the benchmark is fair.

| Model | Region | SNP recall / precision | Indel recall / precision |
|---|---|---|---|
| sup_v430_bacteria_finetuned | unique | 100.00% / 99.97% (3645/3645, 1 FP) | 99.37% / 100% (314/316) |
| sup_v430_bacteria_finetuned | repetitive | 83.4% / 90.5% | 100% / 100% (45/45) |
| sup_v430_bacteria_finetuned | all | 96.8% / 98.2% (F1 97.5%) | 99.45% / 100% |
| sup_v410 (general) | unique | 100% / 100% | 100% / 100% (316/316) |
| sup_v410 (general) | repetitive | 82.3% / 95.7% | 100% / 100% |
| sup_v410 (general) | all | 96.5% / 99.3% (F1 97.9%) | 100% / 100% |

**Reading the results:**
- In unique regions the calling is essentially perfect, for SNPs and indels alike.
- All of the errors are SNPs in repetitive regions (rRNA operons, IS copies), where short reads cannot be placed uniquely.
- Clair3's own result on this sample is SNP recall 99.98%. The gap is most likely our read subset (the first reads in the file, N50 1.3 kb) rather than the caller.
- **Next:** rerun with a random or length-filtered subsample of the full run.

### Rerun with filtered, randomly subsampled reads (2026-11-30)

**Reads:**
- Full SRR27638398, filtered with `chopper -l 2000 -q 10`, then `rasusa reads -c 100 -g 5.3mb -s 42`.
- Result: 91,924 reads, 530 Mb, N50 7.9 kb, mean Q18.3.
- 99.7% of reads mapped; chromosome depth 89.5x.
- Run directory: runs/hall_clair3_filtered.

| Model | SNPs: found / missed / false | Indels: found / missed / false |
|---|---|---|
| sup_v430_bacteria_finetuned | **4531 / 0 / 3** (F1 99.97%); repeats 886/886 | 358 / 3 / 0 (F1 99.58%) |
| sup_v410 (general) | 4454 / 77 / 0 (F1 99.14%); all 77 misses are in repeats | **361 / 0 / 0** (F1 100%) |

**What this shows:**
- Read length was the cause of the first run's repeat errors. With ≥2 kb reads, repetitive-region SNP recall went from 83% to 100% with the bacteria model.
- The results match Clair3's own numbers for this held-out sample (bacteria model: 4530/4531 SNPs, 361/361 indels; general model: 4443/4531 SNPs).
- **Default for bacteria: the bacteria fine-tuned model**, plus a read-length filter of about 2 kb in read QC.
- The 3 missed indels (unique regions) and 3 false SNPs are worth a look in IGV or our viewer.

## SV benchmark: real MG1655 reads against an edited U00096.3 (2026-11-30)

**Reads:**
- MicroBench ERR17025883 (PromethION R10.4.1), filtered to ≥2 kb and ≥Q10, then sampled to 100x.
- Result: 38,894 reads, N50 16.4 kb, mean Q20.5.

**Truth set:** built with `tests/longread/sv_truth.py`, which edits the reference so the real sample appears to carry these SVs.
- 5 IS insertions: IS1D, IS5F, IS3E, IS186C and IS150, 768–1,443 bp. Made by removing those copies from the reference.
- 4 deletions: 200 bp, 2 kb, 10 kb and 50 kb. Made by inserting random blocks.
- 2 inversions: 5 kb and 30 kb.
- IS1H was dropped automatically, because the strain itself differs there (see below).

**Background:** first we called SVs against the unedited U00096.3. Those calls are masked from scoring, and planned events within 5 kb of them are dropped. Sniffles2 and cuteSV agree on what separates DSM 18039 from U00096.3:
- IS1I and IS5U are absent (776 bp and 1,199 bp deletions).
- IS1H is absent, and an IS5 copy is inserted about 1 kb away.
- A 1.8 kb inversion at 1.208 Mb, supported by about 36% of reads. This fits the e14 prophage's invertible segment, a mixed population.
- A 181 bp insertion at 1.097 Mb and a 111 bp deletion at 4.296 Mb.
- Sniffles also emits a whole-genome "DUP" on the circular chromosome, an artefact. Calls larger than 100 kb are ignored.

**Scoring:** truvari bench with `--pctseq 0 --pctsize 0.5 --refdist 1000`, PASS calls only.

| Method | Found | False calls | Notes |
|---|---|---|---|
| Sniffles2 2.8.1 | **11/11** | 8 | All 8 are extra records for the 2 true inversions (a second INV plus BND breakends). Deduplicating gives 0. |
| cuteSV 2.1.4 (ONT settings) | **11/11** | 2 | Both are cuteSV's second (strand) record for each inversion. Deduplicating gives 0. |
| Flye 2.9.7 assembly → minimap2 asm5 → paftools call (INS/DEL) + strand flips (INV) | **11/11** (9 INS/DEL + 2 INV) | 0 | Gives the exact inserted IS sequence. |
| breseq 0.40.2 `-x` (FASTA reference) | 4/11 called (all 4 DELs) + 6 junction-evidence only (4 IS, 2 INV); IS150 missed | 0 (its 2 extra DELs are the real background IS1I/IS1H losses) | IS insertions can't be called as MOB without IS annotation in the reference; ~13 min |

**breseq caveat:** we gave it a plain FASTA. With an annotated GenBank, breseq can name IS insertions as MOB, so it deserves a retest with an annotated reference. Even so, it cannot call inversions or SVs from split reads, which matches its documentation.

**Runtime:** minimap2 plus Sniffles2/cuteSV took about 1 minute. Flye took about 8 minutes (8 CPUs, 100x).

**What this shows:**
- At this read length, all IS insertions, deletions from 200 bp to 50 kb, and inversions are recovered by both alignment-based callers and by the assembly.
- The report must collapse an inversion's multiple records (INV plus BND, or two strand records) into one event.
- Not yet covered:
  - tandem duplications and amplifications (they need simulated reads);
  - IS-flanked deletions and inversions between repeats (harder, because the breakpoints sit in repeats);
  - subpopulation SVs (the e14 inversion is a natural example).

## PacBio HiFi and yeast (2026-11-30, UT HPC)

Same method as above, generalised in `tests/longread/sv_truth.py` (multi-chromosome, Ty elements,
added SNPs/indels) and run with `tests/longread/bench_lr.sbatch`. Small-variant truth = 1000 SNPs + 200
indels (E. coli) or 2500 + 500 (yeast) written into the reference; real strain differences masked.

Data (all subsampled to ~100x; raw files not kept):
- E. coli K-12 MG1655, PacBio "E. coli Gold Standard" (Sequel II HiFi, Q27) - downloads.pacbcloud.com
- S. cerevisiae S288C FCM081 (PRJNA1426933): HiFi SRR37344462 (Sequel IIe, Q26, ~150x) and ONT SRR37344447
  (PromethION, raw Q18, after >=2 kb / >=Q10 filter Q21 -> R10.4.1)
- PacBio 96-plex MG1655 replicates (4 x 25-36x HiFi) - downloaded, not yet benchmarked
- W303 SRR31438604 (Revio HiFi, Q25) for the diploid mix; FCM082 SRR37344461 (S288C diploid) as control
- Not usable: YJM789 SRR32481212 is listed as Revio in ENA but is 2017 CLR subreads (~Q8).

| Dataset | Clair3 SNPs | Clair3 indels | Sniffles2 SVs | cuteSV SVs | Flye asm SVs |
|---|---|---|---|---|---|
| E. coli HiFi (hifi_sequel2 / hifi_revio) | 1000/1000, 0 FP | 200/200, 0 FP | 11/11 | 11/11 | 11/11, 0 FP |
| Yeast HiFi (hifi_sequel2) | 2500/2500, 0 FP | 500/500, 3 FP | 11/11 | 11/11 | 10/11 (inv5000 missed) |
| Yeast HiFi (hifi_revio) | 2500/2500, 0 FP | 500/500, 12 FP | | | |
| Yeast ONT (sup_v500) | 2499/2500, 0 FP | 499/500, 3 FP | 11/11 | 11/11 | 10/11 (inv5000 missed) |
| Yeast ONT (hac_v500) | 2499/2500, 0 FP | 500/500, **64 FP** | | | |

SV false positives are, as before, mostly duplicate INV/BND records at the true inversions and BNDs at
Ty insertion sites (merge in the report). Flye gives 20-25 contigs for yeast and a few false insertions.

**Pipeline consequences**
1. **Sniffles2 2.8.1 skips every contig < 1 Mb unless `--all-contigs` is given** - silently. First yeast run
   called SVs on 4 of 17 chromosomes. Would also drop plasmids (#12). Always pass `--all-contigs`.
2. **Clair3 model must match the basecaller** (hac model on sup-like data: 64 vs 3 false indels). Needs a
   samplesheet/param setting with a sensible default.
3. Human-trained Clair3 HiFi models work on bacteria and yeast (no bacterial HiFi Clair3 results were published).
4. Assembly cross-check: keep optional; default for bacteria only.

### Diploid: S288C (FCM081) 50x + W303 50x HiFi vs R64 (`bench_diploid.sbatch`)

Truth: W303 hifiasm assembly (N50 750 kb) vs R64 with paftools; heterozygous; only regions covered by
exactly one W303 contig, minus FCM081 background, subtelomeres (30 kb) and mito: 8241 small variants,
26 SVs in 11.0 Mb. Clair3 run without the haploid flag.

| Clair3 model | SNPs recall / precision | indels recall / precision (genotype) | FCM082 control: false het calls |
|---|---|---|---|
| hifi_revio | 0.994 / 0.988 | 0.959 / 0.939 | 171 |
| hifi_sequel2 | 0.994 / 0.986 | 0.957 / 0.750 | 312 |

- Genotypes are right: allele-only and genotype-aware scores are almost identical.
- Most false calls are not caller errors: 86 of 133 (revio) sit at positions that are also heterozygous in
  the FCM082 control, ~140 of them in one 20 kb block on chrX (470-490 kb, allele fraction ~0.35, cuteSV
  BND at 483,972 in FCM081). Looks like an extra, diverged copy of that region in the FCM strain family,
  not in R64 - a real feature the haploid-mode background run did not flag. For diploid tests the
  background should come from a diploid-mode run of the reference-strain sample.
- `hifi_revio` is better than `hifi_sequel2` on diploid indels even for Sequel IIe reads.
- SVs: Sniffles2 19/26 (4 FP), cuteSV 18/26 (2 FP), GT concordance 1.0 for found ones. Misses are mostly
  heterozygous full-length Ty insertions (~6 kb): reads split onto other Ty copies and are called as BND /
  DUP or at low VAF. Heterozygous Ty insertions are the hard case; a haplotype-resolved assembly would be
  the way to get them.

## Pipeline validation (feature/longread, 2026-12-01, UT HPC `-profile slurm,hpc_modules`)

The pipeline itself (not the benchmark scripts) on the same reads, scored against the same truth sets:

| Sample | Clair3 model | SNPs | Indels | SVs (raw Sniffles2 VCF) |
|---|---|---|---|---|
| E. coli ATCC 25922 ONT | sup_v430_bacteria_finetuned (samplesheet column) | 4531/4531, 2 FP | 358/361, 0 FP | |
| E. coli ATCC 25922 ONT | default sup_v500 | 4491/4531, 0 FP | 360/361, 0 FP | |
| Yeast FCM081 HiFi | default hifi_revio | 2500/2500, 0 FP | 500/500, 13 FP | 11/11 |
| Yeast FCM081 ONT | default sup_v500 | 2499/2500, 0 FP | 499/500, 3 FP | 11/11 |

Identical to the benchmark runs. The general sup_v500 model misses 40 SNPs in E. coli repeats
(sup_v410: 77); for bacteria set the bacteria model in the samplesheet. In results.json the SV
duplicates are merged (yeast: 54 PASS records -> 41 events, both inversions reported once).

Run time per sample (yeast, ~100x): read filter 2-3 min, minimap2 1.5 min, Clair3 40 s, Sniffles2
7 s; evidence 5.5 min and report 1.5 min here only because of ~3,600 planted variants (a real
evolved strain has tens). Found and fixed during validation:
- evidence step stored whole 10-15 kb reads per variant window (61 GB, >45 min): long reads are now
  clipped to the window (`--clip-reads`, LR_VARIANT_EVIDENCE only); secondary alignments without SEQ skipped;
- `-profile slurm,hpc_modules` fell back to the local executor when hpc_modules used a `process { }`
  block (now dotted assignments + regression test);
- SAMTOOLS_UNMAPPED wrote no reads for single-end samples (`samtools fastq -o` drops reads without
  READ1/READ2 flags; also affected single-end Illumina): now all reads to stdout.
