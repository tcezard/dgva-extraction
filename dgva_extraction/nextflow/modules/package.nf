// One package per study (dgva-extraction package, docs/pipeline.md "Packages"): everything EVA stores for the study,
// gathered from the run's published directories into <output_dir>/packages/<study>/, once the status record is
// written. Then the status record again, with the package step.

process PACKAGE {
    tag "${study}"
    label 'dgva'
    label 'default_time'
    label 'default_mem'

    input:
    tuple val(study), path(record, stageAs: 'record')

    output:
    path 'status.tsv', emit: status

    script:
    // The package is written in place, as hard links to the published files: published from the work directory, it
    // would be copied wherever the work directory is on another file system. The command's own status row (the
    // checks' problems) replaces run_step.sh's, which only says that the command ran.
    """
    DGVA_EXTRACTION="${params.dgva_extraction}" TASK_MINUTES=${task.time ? task.time.toMinutes() : 0} \\
        run_step.sh package "${study}" - ${task.attempt} ${params.max_attempts} - \\
        ${params.dgva_extraction_command} package --run-dir "${params.output_dir}" --study "${study}" \\
        --status-dir record --status-output package_status.tsv
    if [ "\$(cat STATE)" = ok ] && [ -s package_status.tsv ]; then cp package_status.tsv status.tsv; fi
    """
}

process PACKAGE_RECORD {
    tag 'status record'
    label 'dgva'
    label 'short_time'
    label 'small_mem'
    publishDir "${params.output_dir}", mode: 'copy'

    input:
    path plan_dir, stageAs: 'plan'
    path record, stageAs: 'record'
    path status_files, stageAs: 'package_?/status.tsv'
    val trace_file

    output:
    path 'status'

    script:
    """
    trace=()
    [ -n "${trace_file}" ] && [ -s "${trace_file}" ] && trace=(--trace "${trace_file}")
    ${params.dgva_extraction_command} status-record --plan-dir plan --output-dir status \${trace[@]+"\${trace[@]}"} \
        record/status_steps.tsv \$(ls package_*/status.tsv 2>/dev/null)
    """
}
