process amrfinder {
    tag "${meta.id}"
    publishDir { "${params.output}/${meta.id}/amrfinder" }, mode: 'copy', pattern: '*_amrfinderplus_report.tsv'

    input:
        tuple val(meta), path(assembly)
        path organism_map
    output:
        tuple val(meta), path("${meta.id}_amrfinderplus_report.tsv"), path("${meta.id}_amrfinder_organism.txt"), emit: out

    script:
    def prefix    = meta.id
    def species   = meta.species ?: 'Unknown'
    def genus     = meta.genus   ?: 'Unknown'
    def confirmed = meta.species_confirmed ? 'yes' : 'no'
    """
    organism=''
    if [[ '${confirmed}' == "yes" ]]; then
        tr -d '\\r' < ${organism_map} > organisms.tsv
        organism=\$(awk -F'\\t' -v k='${species}' '\$1 == k { print \$2; exit }' organisms.tsv)
        if [[ -z "\$organism" ]]; then
            organism=\$(awk -F'\\t' -v k='${genus}' '\$1 == k { print \$2; exit }' organisms.tsv)
        fi
    fi
    echo "\$organism" > ${prefix}_amrfinder_organism.txt

    amrfinder \\
        --threads ${task.cpus} \\
        -n ${assembly} \\
        --plus \\
        \${organism:+-O "\$organism"} \\
        -o ${prefix}_amrfinderplus_report.tsv
    """
}
