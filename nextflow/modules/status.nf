// The status record of the run: every step's status row, one state per study, and the failures grouped by cause.

process STATUS_RECORD {
    tag 'status record'
    publishDir "${params.output_dir}", mode: 'copy'

    input:
    path plan_dir, stageAs: 'plan'
    path status_files, stageAs: 'status_?/status.tsv'

    output:
    path 'status'

    script:
    """
    ${params.dgva_extraction_command} status-record --plan-dir plan --output-dir status plan/status.tsv status_*/status.tsv
    """
}
