process skani {
    tag "${meta.id}"
    publishDir { "${params.output}/${meta.id}/skani" }, mode: 'copy', pattern: '*_skani.tsv'

    input:
        tuple val(meta), path(assembly), path(references_dir)

    output:
        tuple val(meta), path("${meta.id}_skani.tsv"),           emit: result
        tuple val(meta), path("${meta.id}_skani_species.txt"),   emit: species
        tuple val(meta), path("${meta.id}_skani_confirmed.txt"), emit: confirmed

    script:
    def prefix  = meta.id
    def min_ani = 95
    def min_af  = 50
    """
    skani dist \\
        -t ${task.cpus} \\
        -q ${assembly} \\
        -r ${references_dir}/*.fna \\
        -o ${prefix}_skani.tsv

    tail -n +2 ${prefix}_skani.tsv \\
        | awk -F'\\t' -v af=${min_af} '{ print (\$5 >= af ? 0 : 1) "\\t" \$0 }' \\
        | sort -t\$'\\t' -k1,1n -k4,4gr -k6,6gr -k2,2 \\
        | head -1 | cut -f2- > top_hit.tsv

    awk -F'\\t' '{ n=split(\$1,a,"/"); f=a[n]; sub(/\\.fna\$/,"",f); split(f,b,"__"); print b[1] }' \\
        top_hit.tsv > ${prefix}_skani_species.txt

    awk -F'\\t' -v thr=${min_ani} -v af=${min_af} \\
        '{ ok = (\$3 >= thr && \$5 >= af) } END { print (ok ? "yes" : "no") }' \\
        top_hit.tsv > ${prefix}_skani_confirmed.txt
    """
}
