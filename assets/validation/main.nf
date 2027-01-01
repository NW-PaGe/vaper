#!/usr/bin/env nextflow
//
// Validate one VAPER run against a truth set (accuracy) and between replicates (precision). See README.md.
//

def helpMessage() {
    return """
    Validate one VAPER run against a truth set (accuracy) and between replicates (precision).

    Usage:
      nextflow run ${projectDir} -profile docker --vaper <RUN> --truth <TRUTH.csv> --outdir <OUTDIR> [options]

    Required:
      --vaper             VAPER output directory. Must also hold the validation samplesheet, a CSV with the
                          columns sample, id, run, replicate, fastq_1 and fastq_2 (or use --samplesheet)
      --truth             Truth CSV with the columns id, species, taxon, segment and assembly
      --outdir            Where the results are written

    Options (default):
      --samplesheet       Validation samplesheet, if it is not in --vaper
      --truth_assemblies  Directory of the truth assemblies (the directory holding --truth)
      --min_identity      An assembly is correct when its identity is at least this (0.995)
      --ignore_termini    Ignore insertions and deletions at the ends of the alignment (true)
      --min_compared      Also require this fraction of the truth to be compared; 0 only reports it (0)
      --ntc_pattern       Regular expression that finds NTCs by sample or id, ignoring case (^NTC)
      --container         Container image
      --publish_dir_mode  How results are copied to --outdir (copy)
    """.stripIndent()
}

// A true/false option: newer Nextflow versions pass command line values as text ('false')
def isOn(value) {
    return value.toString() == 'true'
}

def quote(value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

def plainName(String name) {
    return name.replaceAll('[-_]', '').toLowerCase()
}

// Stop on missing, misspelled or malformed options rather than validating with the wrong settings
def checkParams() {
    def required  = ['vaper', 'truth', 'outdir']
    def flags     = ['ignore_termini', 'help']
    def fractions = ['min_identity', 'min_compared']
    def known     = required + flags + fractions + ['samplesheet', 'truth_assemblies', 'ntc_pattern', 'container', 'publish_dir_mode']
    def problems  = []

    // Nextflow may also store --some-option as someOption; report each option once
    params.keySet().findAll { name -> !(name in known) }.unique { name -> plainName(name) }.each { name ->
        def suggestion = known.find { other -> plainName(other) == plainName(name) }
        problems << "unknown option --${name}${suggestion ? " (use --${suggestion})" : ''}"
    }
    required.each { name ->
        if (!params[name] || params[name].toString() == 'true') {
            problems << "--${name} is required"
        }
    }
    flags.each { name ->
        if (!(params[name].toString() in ['true', 'false'])) {
            problems << "--${name} must be true or false, not '${params[name]}'"
        }
    }
    fractions.each { name ->
        def text = params[name].toString()
        if (!text.isNumber() || text.toDouble() < 0 || text.toDouble() > 1) {
            problems << "--${name} must be a fraction from 0 to 1, not '${params[name]}'"
        }
    }
    if (problems) {
        error("Invalid options:\n  ${problems.join('\n  ')}\nUse --help for the list of options.")
    }
}

def directoryOf(String root) {
    return file(root.replaceAll('/+$', ''), checkIfExists: true).toUriString().replaceAll('/+$', '')
}

def exactlyOne(List found, String problem) {
    if (found.size() != 1) {
        error("${problem}, found ${found.size()}${found ? ': ' + found.collect { path -> path.name }.join(', ') : ''}")
    }
    return found[0]
}

// The samplesheet is the one CSV at the top of the VAPER directory that has all of these columns
def locateSamplesheet(String root) {
    def columns = ['sample', 'id', 'run', 'replicate', 'fastq_1', 'fastq_2']
    def found   = files("${root}/*.csv", type: 'file').findAll { path ->
        def lines  = path.text.replace('\uFEFF', '').readLines()
        def header = lines ? lines[0].split(',').collect { name -> name.replace('"', '').trim() } : []
        header.containsAll(columns)
    }
    return exactlyOne(found, "Expected one CSV in ${root} with the columns ${columns.join(', ')} (or use --samplesheet)")
}

// Truth assemblies by the name used in the truth CSV. Names that are not full paths are relative to `root`.
def locateTruthAssemblies(truth, String root) {
    // Excel may put a byte order mark before the first column name
    def names    = truth.splitCsv(header: true, strip: true, quote: '"')
        .collect { row -> row.find { name, _value -> name.replace('\uFEFF', '') == 'assembly' }?.value }
        .findAll()
        .unique()
    def located  = names.collectEntries { name ->
        [(name): file(name.startsWith('/') || name.contains('://') ? name : "${root}/${name}")]
    }
    def missing  = located.findAll { _name, path -> !path.exists() }.values()
    if (missing) {
        error("Truth assemblies not found:\n  ${missing.collect { path -> path.toUriString() }.join('\n  ')}\n" +
            "Names in the truth CSV are relative to ${root}; use --truth_assemblies to change that.")
    }
    return located
}

// Decide what is compared: pick the VAPER assembly for each truth row, and group each id's samples
process PLAN_COMPARISONS {
    input:
    path samplesheet, stageAs: 'samplesheet/*'
    path truth      , stageAs: 'truth/*'
    path summary    , stageAs: 'summary/*'
    val  assemblies

    output:
    path 'plan.json'

    script:
    """
    cat > assemblies.txt << 'END_ASSEMBLIES'
    ${assemblies.join('\n    ')}
    END_ASSEMBLIES

    vaper_validation.py plan \\
        --samplesheet ${samplesheet} \\
        --truth ${truth} \\
        --summary ${summary} \\
        --assemblies assemblies.txt \\
        --ntc-pattern ${quote(params.ntc_pattern)}
    """
}

// Align and compare all assemblies of one id with validate.py
process COMPARE_ASSEMBLIES {
    tag "${id}"
    publishDir "${params.outdir}/alignments", mode: params.publish_dir_mode, pattern: 'comparison/*.aligned.fa', saveAs: { name -> name.tokenize('/')[-1] }

    input:
    tuple val(id), val(rows), path(assemblies, stageAs: 'assemblies/?/*')
    path validate

    output:
    path 'metrics.csv'            , emit: metrics
    path 'comparison/*.aligned.fa', emit: alignments

    script:
    """
    cat > samplesheet.csv << 'END_SAMPLESHEET'
    sample,segment,source,assembly
    ${rows.join('\n    ')}
    END_SAMPLESHEET

    python3 ${validate} \\
        --input samplesheet.csv \\
        --outdir comparison \\
        --outcsv "\${PWD}/metrics.csv" \\
        --min-accuracy ${params.min_identity} \\
        --min-precision ${params.min_identity} \\
        ${isOn(params.ignore_termini) ? '--ignore-termini' : ''}
    """
}

// Judge every comparison and write the result tables
process REPORT {
    publishDir "${params.outdir}", mode: params.publish_dir_mode, pattern: 'results/*.csv', saveAs: { name -> name.tokenize('/')[-1] }

    input:
    path plan
    path metrics, stageAs: 'metrics/?/*'

    output:
    path 'results/*.csv', emit: tables
    stdout                emit: summary

    script:
    """
    vaper_validation.py report \\
        --plan ${plan} \\
        --metrics-dir metrics \\
        --min-identity ${params.min_identity} \\
        --min-compared ${params.min_compared} \\
        --outdir results
    """
}

workflow {
    main:
    if (isOn(params.help)) {
        log.info(helpMessage())
        exit(0)
    }
    // VAPER's own nextflow.config is also read when it is in the launch directory, and breaks this workflow
    if (workflow.manifest.name != 'NW-PaGe/vaper-validation') {
        error("Another nextflow.config is in use. Run from a different directory, or use: nextflow -C ${projectDir}/nextflow.config run ${projectDir} ...")
    }
    checkParams()

    // Inputs
    def run         = directoryOf(params.vaper.toString())
    def samplesheet = params.samplesheet ? file(params.samplesheet, checkIfExists: true) : locateSamplesheet(run)
    def summary     = exactlyOne(files("${run}/VAPER-summary.csv"), "Expected VAPER-summary.csv in ${run}")
    def truth       = file(params.truth, checkIfExists: true)
    def truth_root  = params.truth_assemblies ? directoryOf(params.truth_assemblies.toString()) : truth.parent.toUriString().replaceAll('/+$', '')
    def truth_files = locateTruthAssemblies(truth, truth_root)

    // VAPER writes <outdir>/<sample>/assembly/<sample>_<reference>.fa.gz
    def vaper_files = files("${run}/*/assembly/*.fa.gz").collectEntries { path -> [(path.name): path] }.sort()
    if (!vaper_files) {
        error("No assemblies (<sample>/assembly/*.fa.gz) in ${run}")
    }
    log.info("Samplesheet: ${samplesheet.toUriString()}")
    log.info("${vaper_files.size()} VAPER assemblies, ${truth_files.size()} truth assemblies")

    PLAN_COMPARISONS(samplesheet, truth, summary, vaper_files.keySet().toList())

    ch_groups = PLAN_COMPARISONS.out
        .flatMap { plan -> new groovy.json.JsonSlurperClassic().parseText(plan.text).groups }
        .map { group ->
            [group.id, group.rows, group.files.collect { item -> item.truth ? truth_files[item.name] : vaper_files[item.name] }]
        }

    COMPARE_ASSEMBLIES(ch_groups, file("${projectDir}/validate.py"))

    REPORT(
        PLAN_COMPARISONS.out,
        COMPARE_ASSEMBLIES.out.metrics.collect(sort: { a, b -> a.toString() <=> b.toString() }).ifEmpty([])
    )
    REPORT.out.summary.view { text -> "${text}\nResults: ${params.outdir}" }
}
