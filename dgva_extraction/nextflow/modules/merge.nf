// Merged VCFs (dgva-extraction merge-vcfs, docs/pipeline.md "Merged VCFs"): per study-assembly, the calls of every
// sample and experiment description in one bgzipped, indexed VCF, and the regions VCF compressed; submitted
// placements from an extraction, remapped ones from a study's remappings. Never submitted.

// MERGE and MERGE_LARGE differ only in their labels, as EXTRACT and EXTRACT_LARGE. The command's own status rows
// (one per study-assembly and category) replace run_step.sh's, which only says that the command ran.
def mergeScript(step, study, assembly, task) {
    """
    mkdir -p out
    DGVA_EXTRACTION="${params.dgva_extraction}" TASK_MINUTES=${task.time ? task.time.toMinutes() : 0} \\
        run_step.sh ${step} "${study}" "${assembly}" ${task.attempt} ${params.max_attempts} - \\
        ${params.dgva_extraction_command} merge-vcfs --study "${study}" ${assembly == '-' ? '' : "--assembly ${assembly}"} \\
        --input-dir input --output-dir out \\
        --bcftools "${params.executables.bcftools}" --bgzip "${params.executables.bgzip}" \\
        --status-output merge_status.tsv
    if [ "\$(cat STATE)" = ok ] && [ -s merge_status.tsv ]; then cp merge_status.tsv status.tsv; fi
    # Published from a separate directory: the files of a directory output are not published one by one.
    mkdir -p published
    for file in out/*.vcf.gz out/*.vcf.gz.csi; do [ -e "\$file" ] && ln "\$file" published/; done
    true
    """
}

def publishMerged(name) {
    name.startsWith('published/') ? name.substring(10) : null
}

process MERGE {
    tag "${study} ${assembly}"
    label 'dgva'
    label 'default_time'
    label 'med_mem'
    publishDir "${params.output_dir}/merged/${study}", mode: params.publish_mode, saveAs: { name -> publishMerged(name) }

    input:
    tuple val(study), val(assembly), path(extraction, stageAs: 'input')

    output:
    path 'published/*', emit: files, optional: true
    path 'status.tsv', emit: status

    script:
    mergeScript('merge', study, assembly, task)
}

process MERGE_LARGE {
    tag "${study} ${assembly}"
    label 'dgva'
    label 'med_time'
    label 'big_mem'
    publishDir "${params.output_dir}/merged/${study}", mode: params.publish_mode, saveAs: { name -> publishMerged(name) }

    input:
    tuple val(study), val(assembly), path(extraction, stageAs: 'input')

    output:
    path 'published/*', emit: files, optional: true
    path 'status.tsv', emit: status

    script:
    mergeScript('merge', study, assembly, task)
}

// Every remapped assembly of a study, from its remappings output.
process MERGE_REMAPPED {
    tag "${study}"
    label 'dgva'
    label 'med_time'
    label 'med_mem'
    publishDir "${params.output_dir}/merged/${study}", mode: params.publish_mode, saveAs: { name -> publishMerged(name) }

    input:
    tuple val(study), path(remappings, stageAs: 'input')

    output:
    path 'published/*', emit: files, optional: true
    path 'status.tsv', emit: status

    script:
    mergeScript('merge_remapped', study, '-', task)
}
