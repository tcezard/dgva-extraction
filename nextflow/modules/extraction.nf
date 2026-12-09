// The dgva-extraction steps that read the database: extract (per study-assembly), remappings and DGVa JSON (per
// study).

process EXTRACT {
    tag "${study} ${assembly}"
    label 'database'
    memory { size == 'large' ? params.memory.large : params.memory.small }
    publishDir "${params.output_dir}/extraction/${study}", mode: params.publish_mode, saveAs: { name -> name.startsWith('published/') ? name.substring(10) : null }

    input:
    tuple val(study), val(assembly), val(size), val(fasta), val(report)

    output:
    tuple val(study), val(assembly), path('out', type: 'dir'), env('STATE'), emit: extraction
    path 'published/*', emit: files, optional: true
    path 'status.tsv', emit: status

    script:
    """
    mkdir -p out
    DGVA_EXTRACTION="${params.dgva_extraction}" STEP_TIME_LIMIT="${params.time_limit[size]}" \\
        run_step.sh extract "${study}" "${assembly}" ${task.attempt} ${params.max_attempts} 'out/*.stats.tsv' \\
        ${params.dgva_extraction_command} extract --study "${study}" --assembly "${assembly}" \\
        --fasta "${fasta}" --assembly-report "${report}" --output-dir out
    cp step.log "out/${study}_${assembly}.log"
    # Published from a separate directory: the files of a directory output are not published one by one.
    mkdir -p published && ln out/* published/
    STATE=\$(cat STATE)
    """
}

process REMAPPINGS {
    tag "${study}"
    label 'database'
    publishDir "${params.output_dir}/remappings", mode: params.publish_mode, saveAs: { name -> name.startsWith('status') ? null : name }

    input:
    tuple val(study), val(assemblies), val(fastas), val(reports)

    output:
    path "${study}", emit: remappings, optional: true
    path 'status.tsv', emit: status

    script:
    def table = ['assembly\tfasta\treport'] + [assemblies, fastas, reports].transpose().collect { columns -> columns.join('\t') }
    """
    printf '%s\\n' ${table.collect { line -> "'${line}'" }.join(' ')} > genomes.tsv
    mkdir -p "${study}"
    DGVA_EXTRACTION="${params.dgva_extraction}" STEP_TIME_LIMIT="${params.time_limit.remappings}" \\
        run_step.sh remappings "${study}" - ${task.attempt} ${params.max_attempts} - \\
        ${params.dgva_extraction_command} remappings --study "${study}" --genomes genomes.tsv --output-dir "${study}"
    cp step.log "${study}/${study}.remappings.log"
    # Never submitted: checked with vcf_validator only, listed in <study>.remappings_validation.tsv.
    for vcf in "${study}"/*.remapped.*.vcf; do
        [ -e "\$vcf" ] || continue
        if ${params.vcf_validator} -i "\$vcf" -o "${study}" -r summary > /dev/null 2>&1 \\
                && ! grep -q 'is not valid' "\$vcf".errors_summary.*.txt; then
            printf '%s\\tvalid\\n' "\$(basename "\$vcf")"
        else
            printf '%s\\tinvalid\\n' "\$(basename "\$vcf")"
        fi
    done > "${study}/${study}.remappings_validation.tsv"
    """
}

process DGVA_JSON {
    tag "${study}"
    label 'database'
    publishDir "${params.output_dir}/dgva_json", mode: params.publish_mode, saveAs: { name -> name.startsWith('dgva_json/') ? name.substring(10) : null }

    input:
    tuple val(study), path(extractions, stageAs: 'extraction_?/*')

    output:
    path 'dgva_json/*', emit: files, optional: true
    path 'status.tsv', emit: status

    script:
    """
    mkdir -p extraction dgva_json
    for directory in extraction_*/out; do ln -sf "\$PWD/\$directory"/* extraction/; done
    DGVA_EXTRACTION="${params.dgva_extraction}" STEP_TIME_LIMIT="${params.time_limit.dgva_json}" \\
        run_step.sh dgva_json "${study}" - ${task.attempt} ${params.max_attempts} - \\
        ${params.dgva_extraction_command} dgva-json --study "${study}" --extraction-dir extraction --output-dir dgva_json
    """
}
