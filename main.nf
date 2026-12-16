#!/usr/bin/env nextflow
/*
 * StrainQC-nf — entry point.
 *
 * Usage:
 *   nextflow run . -profile docker \
 *       --input samplesheet.csv --reference ref.gbk \
 *       --variant_caller gatk --ploidy 1
 *
 * Samplesheet CSV columns: sample,fastq_1[,fastq_2][,platform][,clair3_model]
 *   fastq_2       optional (paired-end Illumina)
 *   platform      illumina (default) | ont | hifi   (aliases: nanopore, pacbio)
 *   clair3_model  optional per-sample Clair3 model for long reads (default by platform)
 */
nextflow.enable.dsl = 2

include { STRAINQC } from './workflows/strainqc.nf'

// Many settings are written into the shell scripts of the tasks, so a value such as
// "1; some command" would run on the compute node. Stop before any task starts unless every
// number and true/false setting fits nextflow_schema.json. Values can arrive as text (--ploidy 2),
// so their text form is compared.
def checkSettings(settings, schemaFile) {
    def schema = new groovy.json.JsonSlurper().parseText(schemaFile.text)
    schema['$defs'].each { group, section ->
        section.properties.each { name, rule ->
            def text    = settings[name].toString()
            def problem = null
            if (rule.type == 'boolean') {
                if (!(text in ['true', 'false'])) problem = 'must be true or false'
            }
            else if (rule.type in ['integer', 'number']) {
                def isNumber = rule.type == 'integer' ? text ==~ /-?[0-9]+/
                                                      : text ==~ /-?[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?/
                if (!isNumber)
                    problem = rule.type == 'integer' ? 'must be a whole number' : 'must be a number'
                else if (rule.minimum != null && new BigDecimal(text) < rule.minimum)
                    problem = "must be at least ${rule.minimum}"
                else if (rule.maximum != null && new BigDecimal(text) > rule.maximum)
                    problem = "must be at most ${rule.maximum}"
            }
            // Text settings that reach a script: same rule as clair3_model in the samplesheet.
            else if (name.startsWith('clair3_model')) {
                if (!(text ==~ /[A-Za-z0-9._\/+-]+/)) problem = 'may only contain letters, digits and . _ / + -'
            }
            if (problem) error "Invalid setting --${name}: ${problem}"
        }
    }
}

workflow {
    checkSettings(params, file("${projectDir}/nextflow_schema.json"))
    if (!params.input)     error "Provide --input <samplesheet.csv>"
    if (!params.reference) error "Provide --reference <genome.gbk|.fasta>"
    if (!(params.variant_caller in ['gatk', 'breseq']))
        error "--variant_caller must be 'gatk' or 'breseq' (got '${params.variant_caller}')"

    // Read the samplesheet up front so it can be validated before any task runs.
    def sheet    = file(params.input, checkIfExists: true)
    def sheetDir = sheet.parent
    def rows     = sheet.splitCsv(header: true)
    if (!rows || !rows[0].containsKey('sample') || !rows[0].containsKey('fastq_1'))
        error "Samplesheet ${sheet.name} needs a header with at least: sample,fastq_1[,fastq_2]"
    def ids   = rows.collect { it.sample }
    def dupes = ids.findAll { id -> ids.count(id) > 1 }.unique()
    if (dupes)
        error "Duplicate sample ids in ${sheet.name}: ${dupes.join(', ')} — ids key every output folder and join"

    // CNV runs only when the named parent is actually in the samplesheet; a typo would
    // otherwise skip CNV silently while the run still succeeds.
    if (params.parent_sample) {
        if (!(params.parent_sample in ids))
            error "--parent_sample '${params.parent_sample}' is not a sample in ${sheet.name} (samples: ${ids.join(', ')})"
        if (params.variant_caller != 'gatk')
            log.warn "--parent_sample is set but CNV calling runs only on the GATK path; it is ignored for '${params.variant_caller}'"
    }

    // Sequencing platform per row: short reads go to breseq/GATK (--variant_caller), long reads
    // to the long-read path. Normalise aliases and reject anything we cannot route.
    def PLATFORMS = ['': 'illumina', 'illumina': 'illumina', 'ont': 'ont', 'nanopore': 'ont',
                     'hifi': 'hifi', 'pacbio': 'hifi', 'pacbio_hifi': 'hifi']
    def platformOf = { row -> PLATFORMS[(row.platform ?: '').trim().toLowerCase()] }
    rows.each { row ->
        if (platformOf(row) == null)
            error "Sample '${row.sample}': unknown platform '${row.platform}' (use illumina, ont or hifi)"
        if (platformOf(row) != 'illumina' && row.fastq_2)
            error "Sample '${row.sample}': long reads (${platformOf(row)}) take one FASTQ; leave fastq_2 empty"
        // The model name is substituted into the CLAIR3 bash script, so allow only plain
        // names / paths (nf-schema's pattern in assets/schema_input.json is not enforced at run time).
        if (row.clair3_model && !(row.clair3_model ==~ /[A-Za-z0-9._\/+-]+/))
            error "Sample '${row.sample}': clair3_model '${row.clair3_model}' may only contain letters, digits and . _ / + -"
    }
    def run_short = rows.any { platformOf(it) == 'illumina' }
    def run_long  = rows.any { platformOf(it) != 'illumina' }
    def parentRow = params.parent_sample ? rows.find { it.sample == params.parent_sample } : null
    if (parentRow && platformOf(parentRow) != 'illumina')
        log.warn "--parent_sample '${params.parent_sample}' is a long-read sample; CNV calling runs only on the GATK path and is skipped"

    // Parse rows → [ meta, [reads] ]. Read paths may be absolute, a URL, or relative to the
    // samplesheet's own directory (keeps bundled test fixtures portable).
    def resolveRead = { p ->
        (p =~ /^([a-z]+:\/\/|\/)/) ? file(p, checkIfExists: true)
                                   : file("${sheetDir}/${p}", checkIfExists: true)
    }
    ch_reads = Channel
        .fromList(rows)
        .map { row ->
            def meta  = [ id: row.sample, platform: platformOf(row), clair3_model: row.clair3_model ?: null ]
            def reads = row.fastq_2 ? [ resolveRead(row.fastq_1), resolveRead(row.fastq_2) ]
                                    : [ resolveRead(row.fastq_1) ]
            [ meta, reads ]
        }

    ch_reference = file(params.reference, checkIfExists: true)

    STRAINQC(ch_reads, ch_reference, run_short, run_long)
}

workflow.onComplete {
    log.info ( workflow.success
        ? "✅ StrainQC-nf finished. Results in ${params.outdir}/"
        : "❌ StrainQC-nf failed — see .nextflow.log" )
}
