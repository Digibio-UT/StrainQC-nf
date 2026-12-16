/*
 * Main StrainQC workflow. Each sample goes down one variant-calling path, chosen by its
 * samplesheet `platform`:
 *   illumina (default) -> breseq | gatk   (per --variant_caller)
 *   ont | hifi         -> long-read path  (minimap2 + Clair3 + Sniffles2; modules/local/longread.nf)
 * All paths converge on a single EMIT_RESULTS process that produces the frozen results.json contract.
 *
 * ⚠️  The EMIT_RESULTS input is a 12-slot tuple (see modules/local/report.nf). Absent optional
 *     slots are filled with the empty placeholder assets/NO_FILE, which emit_results.py reads
 *     as "step skipped". meta.caller tells EMIT_RESULTS which path produced the sample.
 */

include { BRESEQ }                                       from '../modules/local/breseq.nf'
include { PREPARE_REFERENCE; BWA_MEM2_ALIGN;
          GATK_MARKDUPLICATES; GATK_CALL }               from '../modules/local/gatk.nf'
include { SAMTOOLS_DEPTH; SAMTOOLS_FLAGSTAT; SAMTOOLS_UNMAPPED;
          VARIANT_EVIDENCE; BRESEQ_COVERAGE }            from '../modules/local/qc.nf'
include { SAMTOOLS_DEPTH    as LR_SAMTOOLS_DEPTH;
          SAMTOOLS_FLAGSTAT as LR_SAMTOOLS_FLAGSTAT;
          SAMTOOLS_UNMAPPED as LR_SAMTOOLS_UNMAPPED;
          VARIANT_EVIDENCE  as LR_VARIANT_EVIDENCE }     from '../modules/local/qc.nf'
include { KRAKEN2;
          MASH_SCREEN as MASH_RAW;
          MASH_SCREEN as MASH_UNMAPPED;
          BLASTN_REMOTE }                               from '../modules/local/contamination.nf'
include { KRAKEN2     as LR_KRAKEN2;
          MASH_SCREEN as LR_MASH_RAW;
          MASH_SCREEN as LR_MASH_UNMAPPED }             from '../modules/local/contamination.nf'
include { CNVKIT_REFERENCE; CNVKIT_CALL }               from '../modules/local/cnv.nf'
include { LR_PREPARE_REFERENCE; LR_READ_FILTER;
          MINIMAP2_ALIGN; CLAIR3; SNIFFLES }             from '../modules/local/longread.nf'
include { EMIT_RESULTS }                                 from '../modules/local/report.nf'

workflow STRAINQC {

    take:
    ch_reads          // [ meta (id, platform, clair3_model), [reads] ]
    ch_reference      // path
    run_short         // boolean: any illumina rows in the samplesheet
    run_long          // boolean: any ont / hifi rows

    main:
    // Empty placeholder for optional EMIT_RESULTS slots (emit_results.py reads empty → skipped).
    def NF = file("${projectDir}/assets/NO_FILE")

    // Helper: coalesce a joined channel value (may be null from remainder joins) to NF.
    def orNF = { v -> v ?: NF }

    def kdb = params.kraken2_db ? file(params.kraken2_db) : []
    def mdb = params.mash_db    ? file(params.mash_db)    : []

    def ch_short = ch_reads.filter { meta, reads -> meta.platform == 'illumina' }
    def ch_long  = ch_reads.filter { meta, reads -> meta.platform != 'illumina' }

    def ch_report_short = Channel.empty()
    def ch_report_long  = Channel.empty()

    if (run_short && params.variant_caller == 'gatk') {
        // ch_reference is a plain file value, so PREPARE_REFERENCE's output is already a value
        // channel and broadcasts to every sample's process (verified by mutation test).
        PREPARE_REFERENCE(ch_reference)
        def refset = PREPARE_REFERENCE.out.refset

        BWA_MEM2_ALIGN(ch_short, refset)
        GATK_MARKDUPLICATES(BWA_MEM2_ALIGN.out.bam)
        def bam = GATK_MARKDUPLICATES.out.bam                 // [meta, bam, bai]
        GATK_CALL(bam, refset)

        SAMTOOLS_DEPTH(bam)
        SAMTOOLS_FLAGSTAT(bam)
        SAMTOOLS_UNMAPPED(bam)

        def bam_vcf = bam.join(GATK_CALL.out.vcf)             // [meta, bam, bai, vcf]
        VARIANT_EVIDENCE(bam_vcf, refset)

        // Copy-number / aneuploidy (CNVkit), cohort step — only when an ancestor is named.
        // The parent BAM builds the reference; each evolved sample is called against it
        // (mirrors Ottilie et al.'s parent-normalised coverage). Off by default → single-sample
        // UI runs and -profile test are unchanged; the parent gets no cnv (NF placeholder).
        def ch_cnv = Channel.empty()
        if (params.parent_sample) {
            def parent_bam  = bam.filter { meta, b, i -> meta.id == params.parent_sample }
            def evolved_bam = bam.filter { meta, b, i -> meta.id != params.parent_sample }
            CNVKIT_REFERENCE(parent_bam, refset)
            // REQUIRED .first(): parent_bam is a (filtered) queue channel, so the reference
            // arrives as a one-item queue channel that would be consumed by the first
            // CNVKIT_CALL only. .first() makes it a value channel → every evolved sample.
            // Guarded by the 3-sample stub test in tests/main.nf.test.
            CNVKIT_CALL(evolved_bam, CNVKIT_REFERENCE.out.reference.first(), refset)
            ch_cnv = CNVKIT_CALL.out.cnv                       // [meta, cnv.json]
        }

        // Contamination (matches old app): Kraken2 on UNMAPPED → contaminants;
        // MASH on RAW reads → mash_results (identifies dominant + contaminant strains);
        // MASH on UNMAPPED → mash_unmapped_results. Each skipped if its DB param is unset.
        KRAKEN2(SAMTOOLS_UNMAPPED.out.unmapped, kdb)
        MASH_RAW(ch_short, mdb)
        MASH_UNMAPPED(SAMTOOLS_UNMAPPED.out.unmapped, mdb)

        // Assemble the EMIT_RESULTS tuple keyed by meta, filling gaps with NF.
        // (reference is one value for all samples → appended in the map, not joined.)
        ch_report_short = GATK_CALL.out.vcf                                 // [meta, vcf]
            .join(SAMTOOLS_DEPTH.out.coverage,       remainder: true)
            .join(SAMTOOLS_FLAGSTAT.out.flagstat,    remainder: true)
            .join(KRAKEN2.out.report,                remainder: true)
            .join(MASH_RAW.out.screen,               remainder: true)
            .join(MASH_UNMAPPED.out.screen,          remainder: true)
            .join(VARIANT_EVIDENCE.out.evidence,     remainder: true)
            .join(SAMTOOLS_UNMAPPED.out.unmapped,    remainder: true)
            .join(ch_cnv,                            remainder: true)
            .map { meta, vcf, cov, flag, krak, mashraw, mashunmap, evid, unmap, cnv ->
                tuple(meta + [caller: 'gatk'], vcf, ch_reference,
                      orNF(cov), orNF(flag), orNF(krak),
                      orNF(mashraw), orNF(mashunmap),
                      NF /*blast fallback: TODO wire BLASTN_REMOTE when no kraken DB*/,
                      orNF(evid), orNF(unmap), orNF(cnv), NF /*sv: long-read path only*/)
            }

    } else if (run_short) {   // ── breseq path ───────────────────────────────────────
        BRESEQ(ch_short, ch_reference)

        // Coverage from breseq's own BAM (so results.json gets coverage_file → the frontend
        // renders the coverage plot + genome browser). read_stats/evidence come from the
        // breseq output/ tree, which emit_results.py reads directly from breseq-dir.
        BRESEQ_COVERAGE(BRESEQ.out.outdir)

        // contamination on RAW reads (breseq path; breseq's own unmapped extraction TODO)
        KRAKEN2(ch_short, kdb)
        MASH_RAW(ch_short, mdb)

        ch_report_short = BRESEQ.out.outdir                                 // [meta, outdir]
            .join(BRESEQ_COVERAGE.out.coverage, remainder: true)
            .join(KRAKEN2.out.report,           remainder: true)
            .join(MASH_RAW.out.screen,          remainder: true)
            .map { meta, outdir, cov, krak, mash ->
                tuple(meta + [caller: 'breseq'], outdir, ch_reference,
                      orNF(cov), NF /*flagstat: breseq read_stats come from summary.html*/,
                      orNF(krak), orNF(mash),
                      NF /*mash_unmapped*/, NF /*blast*/, NF /*evidence*/, NF /*unmapped*/,
                      NF /*cnv: breseq path has no CNV step*/, NF /*sv*/)
            }
    }

    if (run_long) {   // ── long-read path (ONT / PacBio HiFi) ─────────────────────────
        LR_PREPARE_REFERENCE(ch_reference)
        def lr_ref = LR_PREPARE_REFERENCE.out.refset                        // [fasta, fai]

        LR_READ_FILTER(ch_long, lr_ref)
        MINIMAP2_ALIGN(LR_READ_FILTER.out.reads, lr_ref)
        def lr_bam = MINIMAP2_ALIGN.out.bam                                 // [meta, bam, bai]
        CLAIR3(lr_bam, lr_ref)
        SNIFFLES(lr_bam, lr_ref)

        LR_SAMTOOLS_DEPTH(lr_bam)
        LR_SAMTOOLS_FLAGSTAT(lr_bam)
        LR_SAMTOOLS_UNMAPPED(lr_bam)
        // VARIANT_EVIDENCE takes the GATK refset shape [fasta, index files, dict]; only the
        // FASTA (+ .fai) is used, so the dict slot gets the placeholder.
        LR_VARIANT_EVIDENCE(lr_bam.join(CLAIR3.out.vcf), lr_ref.map { fa, fai -> tuple(fa, fai, NF) })

        LR_KRAKEN2(LR_SAMTOOLS_UNMAPPED.out.unmapped, kdb)
        LR_MASH_RAW(ch_long, mdb)
        LR_MASH_UNMAPPED(LR_SAMTOOLS_UNMAPPED.out.unmapped, mdb)

        ch_report_long = CLAIR3.out.vcf                                     // [meta, vcf]
            .join(LR_SAMTOOLS_DEPTH.out.coverage,    remainder: true)
            .join(LR_SAMTOOLS_FLAGSTAT.out.flagstat, remainder: true)
            .join(LR_KRAKEN2.out.report,             remainder: true)
            .join(LR_MASH_RAW.out.screen,            remainder: true)
            .join(LR_MASH_UNMAPPED.out.screen,       remainder: true)
            .join(LR_VARIANT_EVIDENCE.out.evidence,  remainder: true)
            .join(LR_SAMTOOLS_UNMAPPED.out.unmapped, remainder: true)
            .join(SNIFFLES.out.vcf,                  remainder: true)
            .map { meta, vcf, cov, flag, krak, mashraw, mashunmap, evid, unmap, sv ->
                tuple(meta + [caller: 'clair3'], vcf, ch_reference,
                      orNF(cov), orNF(flag), orNF(krak),
                      orNF(mashraw), orNF(mashunmap), NF /*blast*/,
                      orNF(evid), orNF(unmap), NF /*cnv: not on the long-read path yet*/, orNF(sv))
            }
    }

    EMIT_RESULTS(ch_report_short.mix(ch_report_long))

    emit:
    results = EMIT_RESULTS.out.results
}
