// The eva-sub-cli submission directory of a study (dgva-extraction metadata, with the renamed FASTAs), and its
// validation by eva-sub-cli with call-home off.

process METADATA {
    tag "${study}"
    // The BioSamples cache is one file shared by every study: one study at a time.
    maxForks 1
    publishDir "${params.output_dir}/submission", mode: 'copy', saveAs: { name -> name.startsWith('status') ? null : name }

    input:
    tuple val(study), path(extractions, stageAs: 'extraction_?/*'), val(assemblies), path(fastas, stageAs: 'fasta_?/*'), val(reports)

    output:
    tuple val(study), path("${study}"), env('STATE'), emit: submission
    path 'status.tsv', emit: status

    script:
    def fasta_list = fastas instanceof List ? fastas : [fastas]
    def table = ['assembly\tfasta\treport'] +
        [assemblies, fasta_list.collect { fasta -> fasta.toRealPath().toString() }, reports].transpose().collect { columns -> columns.join('\t') }
    """
    mkdir -p extraction
    for directory in extraction_*/out; do ln -sf "\$PWD/\$directory"/* extraction/; done
    printf '%s\\n' ${table.collect { line -> "'${line}'" }.join(' ')} > genomes.tsv
    DGVA_EXTRACTION="${params.dgva_extraction}" STEP_TIME_LIMIT="${params.time_limit.metadata}" \\
        run_step.sh metadata "${study}" - ${task.attempt} ${params.max_attempts} - \\
        ${params.dgva_extraction_command} metadata --study "${study}" --extraction-dir extraction \\
        --genomes genomes.tsv --output-dir "${study}" --biosamples-cache "${params.biosamples_cache}"
    STATE=\$(cat STATE)
    """
}

process VALIDATE {
    tag "${study}"
    label 'cpu'
    publishDir "${params.output_dir}/validation/${study}", mode: 'copy', saveAs: { name -> name.startsWith('status') ? null : name }

    input:
    tuple val(study), path(submission)

    output:
    path "validation_output", optional: true
    path 'status.tsv', emit: status

    script:
    """
    PATH="${params.eva_sub_cli_bin}:\$PATH" DGVA_EXTRACTION="${params.dgva_extraction}" \\
        STEP_TIME_LIMIT="${params.time_limit.validate}" \\
        run_step.sh validate "${study}" - ${task.attempt} ${params.max_attempts} - \\
        ${params.eva_sub_cli_python} "\$(command -v validate_submission.py)" "\$PWD/${submission}"
    cp -r "${submission}/validation_output" . 2>/dev/null || true
    """
}
