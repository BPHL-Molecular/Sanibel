process mlst {
    tag "${meta.id}"
    publishDir { "${params.output}/${meta.id}/mlst" }, mode: 'copy', pattern: '*.mlst'

    input:
        tuple val(meta), path(assembly)
        path scheme_map
    output:
        tuple val(meta), path("${meta.id}.mlst"), emit: out
        tuple val(meta), path("${meta.id}_mlst_cc.txt"), emit: cc

    script:
    def prefix  = meta.id
    def species = meta.species ?: 'Unknown'
    def genus   = meta.genus   ?: 'Unknown'
    """
    mlst ${assembly} --nopath > auto.tsv
    scheme=\$(cut -f2 auto.tsv | head -n1)

    tr -d '\\r' < ${scheme_map} > schemes.tsv
    allowed=\$(awk -F'\\t' -v k='${species}' '\$1 == k { print \$2; exit }' schemes.tsv)
    if [[ -z "\$allowed" ]]; then
        allowed=\$(awk -F'\\t' -v k='${genus}' '\$1 == k { print \$2; exit }' schemes.tsv)
    fi

    if [[ '${genus}' == "Unknown" || "\$allowed" == "none" ]]; then
        awk -F'\\t' -v OFS='\\t' '{ print \$1, "not_run", "not_run" }' auto.tsv > ${prefix}.mlst
    elif [[ -z "\$allowed" ]]; then
        mv auto.tsv ${prefix}.mlst
    elif [[ ",\$allowed," == *",\$scheme,"* ]]; then
        mv auto.tsv ${prefix}.mlst
    else
        forced=\${allowed%%,*}
        if mlst --list | tr ' ' '\\n' | grep -qx "\$forced"; then
            echo "mlst: auto picked '\$scheme' for ${species}, forcing '\$forced'" >&2
            mlst ${assembly} --scheme "\$forced" --nopath > ${prefix}.mlst
        else
            echo "mlst: WARNING '\$forced' is not in the mlst db, keeping auto '\$scheme'" >&2
            mv auto.tsv ${prefix}.mlst
        fi
    fi

    final_scheme=\$(cut -f2 ${prefix}.mlst | head -n1)
    final_st=\$(cut -f3 ${prefix}.mlst | head -n1)
    profiles="\$(dirname "\$(readlink -f "\$(command -v mlst)")")/../db/pubmlst/\${final_scheme}/\${final_scheme}.txt"
    if ! head -n1 "\$profiles" 2>/dev/null | tr '\\t' '\\n' | grep -qx clonal_complex; then
        echo "Not applicable" > ${prefix}_mlst_cc.txt
    else
        cc=\$(awk -F'\\t' -v st="\$final_st" 'NR == 1 { for (i = 1; i <= NF; i++) if (\$i == "clonal_complex") c = i; next } \$1 == st { print \$c; exit }' "\$profiles")
        echo "\${cc:-Not assigned}" > ${prefix}_mlst_cc.txt
    fi
    """
}
