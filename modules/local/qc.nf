/*
 * samtools QC + evidence pre-compute. Ports wrappers.py:
 *   run_samtools_depth, run_samtools_flagstat, run_samtools_extract_unmapped,
 *   extract_variant_read_evidence
 *
 * KEY re-platform decision (open strategy Q2): coverage downsampling and per-variant
 * read-evidence JSON are PRE-COMPUTED here in-pipeline, so the API only serves files
 * instead of re-reading BAMs on demand (expensive on cloud object storage).
 */

process SAMTOOLS_DEPTH {
    tag   { meta.id }
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("coverage.tsv"), emit: coverage

    script:
    """
    samtools depth -a ${bam} > coverage.tsv
    """

    stub:
    "touch coverage.tsv"
}

// Coverage for the breseq path — runs samtools depth on breseq's own alignment
// (<outdir>/data/reference.bam), mirroring the old app so results.json gets coverage_file
// (the frontend gates BOTH the coverage plot and the genome browser on that field).
process BRESEQ_COVERAGE {
    tag   { meta.id }
    label 'process_low'

    input:
    tuple val(meta), path(breseq_out)

    output:
    tuple val(meta), path("coverage.tsv"), emit: coverage, optional: true

    script:
    // breseq_out is staged as a symlink; reference the BAM by path (path resolution follows
    // the symlink, unlike `find`, which won't descend a symlinked starting point).
    """
    if [ -f ${breseq_out}/data/reference.bam ]; then
        samtools depth -a ${breseq_out}/data/reference.bam > coverage.tsv
    fi
    """

    stub:
    "touch coverage.tsv"
}

process SAMTOOLS_FLAGSTAT {
    tag   { meta.id }
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("flagstat.txt"), emit: flagstat

    script:
    "samtools flagstat ${bam} > flagstat.txt"

    stub:
    "touch flagstat.txt"
}

process SAMTOOLS_UNMAPPED {
    tag   { meta.id }
    label 'process_low'
    publishDir "${params.outdir}/${meta.id}/gatk", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("unmapped.fastq"), emit: unmapped, optional: true

    script:
    """
    samtools view -b -f 4 -o unmapped.bam ${bam}
    # All reads to stdout: `samtools fastq -o` writes only READ1/READ2-flagged reads, which
    # silently dropped every single-end (incl. long-read) sample. Paired reads stay interleaved.
    samtools fastq unmapped.bam > unmapped.fastq || true
    [ -s unmapped.fastq ] || rm -f unmapped.fastq
    """

    stub:
    "touch unmapped.fastq"
}

// Pre-compute per-variant read-evidence JSON (the /evidence endpoint just serves these).
process VARIANT_EVIDENCE {
    tag   { meta.id }
    label 'process_medium'
    publishDir "${params.outdir}/${meta.id}/gatk", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai), path(vcf)
    tuple path(fasta), path(fai_and_index), path(dict)

    output:
    tuple val(meta), path("evidence"), emit: evidence

    script:
    """
    mkdir -p evidence
    extract_evidence.py --bam ${bam} --ref ${fasta} --vcf ${vcf} \\
        --window ${params.evidence_window} --max-reads ${params.evidence_max_reads} \\
        --out evidence ${task.ext.args ?: ''}
    """

    stub:
    "mkdir -p evidence"
}
