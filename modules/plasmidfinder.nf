process plasmidfinder {
    tag "${meta.id}"
    publishDir { "${params.output}/${meta.id}/plasmidfinder" }, mode: 'copy', pattern: '*_plasmidfinder.json'

    input:
        tuple val(meta), path(reads)
    output:
        path("${meta.id}_plasmidfinder.json")
        path("plasmidfinder_db_version.txt"), emit: db_version

    script:
    """
    mkdir -p plasmidfinder_out
    python -m plasmidfinder -i ${reads[0]} ${reads[1]} -o plasmidfinder_out
    mv results_*.json ${meta.id}_plasmidfinder.json

    grep -o '"database_version": *"[^"]*"' ${meta.id}_plasmidfinder.json \\
        | head -1 | sed 's/.*"\\([^"]*\\)"\$/\\1/' > plasmidfinder_db_version.txt
    """
}
