/*
 * Long-read path (Oxford Nanopore R10.4.1, PacBio HiFi). Benchmarked in docs/longread_research.md:
 *   reads -> (ONT: chopper length/quality filter) -> (rasusa coverage cap) -> minimap2
 *         -> Clair3 (SNPs/indels) + Sniffles2 (structural variants)
 *
 * Every process here carries the `longread` label: it runs in the long-read image
 * (params.strainqc_longread_container) or, under -profile hpc_modules, in the conda env
 * activated by params.hpc_longread_pre_command. Both are built from containers/longread.environment.yml.
 * Downstream steps (coverage, flagstat, unmapped reads, read evidence, Kraken2/MASH, report)
 * are the shared modules used by the short-read path.
 */

// GenBank -> FASTA + samtools faidx (no BWA / GATK indexes needed for minimap2).
process LR_PREPARE_REFERENCE {
    tag   { reference.baseName }
    label 'process_low'
    label 'longread'

    input:
    path reference

    output:
    tuple path("lr_reference.fasta"), path("lr_reference.fasta.fai"), emit: refset
    path "versions.yml", emit: versions

    script:
    """
    case "${reference}" in
        *.gbk|*.gb|*.genbank) gbk_to_fasta.py "${reference}" lr_reference.fasta ;;
        *.gz)                 gzip -dc "${reference}" > lr_reference.fasta ;;
        *)                    cp "${reference}" lr_reference.fasta ;;
    esac
    samtools faidx lr_reference.fasta

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | cut -d' ' -f2)
    END_VERSIONS
    """

    stub:
    "touch lr_reference.fasta lr_reference.fasta.fai versions.yml"
}

// ONT: drop short / low-quality reads (chopper). HiFi reads are already >= Q20 and pass through.
// Then cap the depth at params.lr_max_coverage x of the reference (rasusa, fixed seed) so run
// time stays predictable; 0 disables the cap.
process LR_READ_FILTER {
    tag   { meta.id }
    label 'process_medium'
    label 'longread'
    publishDir "${params.outdir}/${meta.id}/longread", mode: 'copy', pattern: '*.tsv'

    input:
    tuple val(meta), path(reads)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("${meta.id}.filtered.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.read_stats.tsv"),    emit: stats
    path "versions.yml", emit: versions

    script:
    def filter = meta.platform == 'ont'
        ? "| chopper --minlength ${params.lr_min_length} --quality ${params.lr_min_quality} --threads ${task.cpus}"
        : ''
    """
    # chopper reads plain FASTQ on stdin; gzip -dcf passes uncompressed input through.
    gzip -dcf ${reads} ${filter} > filtered.fastq

    if [ ${params.lr_max_coverage} -gt 0 ]; then
        GSIZE=\$(awk '{s+=\$2} END{print s}' ${fai})
        rasusa reads --coverage ${params.lr_max_coverage} --genome-size \$GSIZE --seed 42 \\
            -o ${meta.id}.filtered.fastq.gz filtered.fastq
    else
        gzip -c filtered.fastq > ${meta.id}.filtered.fastq.gz
    fi
    rm -f filtered.fastq

    printf 'stage\\t' > ${meta.id}.read_stats.tsv
    seqkit stats -a -T ${reads} | head -1 >> ${meta.id}.read_stats.tsv
    { printf 'input\\t';  seqkit stats -a -T ${reads} | tail -1
      printf 'used\\t';   seqkit stats -a -T ${meta.id}.filtered.fastq.gz | tail -1; } >> ${meta.id}.read_stats.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        chopper: \$(chopper --version 2>&1 | sed 's/chopper //')
        rasusa: \$(rasusa --version 2>&1 | sed 's/rasusa //')
        seqkit: \$(seqkit version | sed 's/seqkit v//')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${meta.id}.filtered.fastq.gz
    touch ${meta.id}.read_stats.tsv versions.yml
    """
}

process MINIMAP2_ALIGN {
    tag   { meta.id }
    label 'process_high'
    label 'longread'
    publishDir "${params.outdir}/${meta.id}/longread", mode: 'copy', pattern: '*.bam*'

    input:
    tuple val(meta), path(reads)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), path("${meta.id}.sorted.bam.bai"), emit: bam
    path "versions.yml", emit: versions

    script:
    def preset = meta.platform == 'hifi' ? 'map-hifi' : 'lr:hq'   // lr:hq = ONT R10 / Q20+ reads
    def pl     = meta.platform == 'hifi' ? 'PACBIO' : 'ONT'
    """
    minimap2 -ax ${preset} -t ${task.cpus} \\
        -R '@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:${pl}' \\
        ${fasta} ${reads} \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.sorted.bam
    samtools index ${meta.id}.sorted.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
        samtools: \$(samtools --version | head -1 | cut -d' ' -f2)
    END_VERSIONS
    """

    stub:
    "touch ${meta.id}.sorted.bam ${meta.id}.sorted.bam.bai versions.yml"
}

// SNPs and small indels. The model must match the basecaller (ONT) or instrument (HiFi):
// per-sample `clair3_model` column, else --clair3_model_ont / --clair3_model_hifi.
// Models ship inside the Clair3 package (<bin>/models/<name>); a full path also works.
process CLAIR3 {
    tag   { meta.id }
    label 'process_high'
    label 'longread'
    publishDir "${params.outdir}/${meta.id}/longread", mode: 'copy', pattern: '*.vcf'

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("${meta.id}.clair3.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    def model    = meta.clair3_model ?: (meta.platform == 'hifi' ? params.clair3_model_hifi : params.clair3_model_ont)
    def ploidy   = params.ploidy as int == 1 ? '--haploid_precise' : ''
    """
    case "${model}" in
        /*) MODEL="${model}" ;;
        *)  MODEL="\$(dirname \$(command -v run_clair3.sh))/models/${model}" ;;
    esac
    [ -d "\$MODEL" ] || { echo "Clair3 model not found: \$MODEL" >&2; exit 1; }

    run_clair3.sh --bam_fn=${bam} --ref_fn=${fasta} --threads=${task.cpus} \\
        --platform=${meta.platform} --model_path="\$MODEL" --output=clair3_out \\
        --include_all_ctgs ${ploidy}

    # Keep PASS calls only; LowQual records would otherwise reach the report as mutations.
    gzip -dc clair3_out/merge_output.vcf.gz | awk '/^#/ || \$7 == "PASS"' > ${meta.id}.clair3.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clair3: \$(run_clair3.sh --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
        clair3_model: ${model}
    END_VERSIONS
    """

    stub:
    "touch ${meta.id}.clair3.vcf versions.yml"
}

// Structural variants. --all-contigs is REQUIRED: Sniffles2 otherwise skips every contig
// shorter than 1 Mb without a warning (plasmids, 13 of 17 yeast chromosomes).
process SNIFFLES {
    tag   { meta.id }
    label 'process_medium'
    label 'longread'
    publishDir "${params.outdir}/${meta.id}/longread", mode: 'copy', pattern: '*.vcf'

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("${meta.id}.sniffles.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    sniffles --all-contigs --input ${bam} --reference ${fasta} \\
        --vcf ${meta.id}.sniffles.vcf --threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sniffles: \$(sniffles --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    END_VERSIONS
    """

    stub:
    "touch ${meta.id}.sniffles.vcf versions.yml"
}
