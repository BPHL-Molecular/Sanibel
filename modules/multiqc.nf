process multiqc {
    tag "${meta.id}"
    publishDir { "${params.output}/${meta.id}/multiqc" }, mode: 'copy'

    input:
        tuple val(meta), path(reports)
    output:
        tuple val(meta), path("multiqc_report.html"), emit: report

    script:
    """
    multiqc .
    """
}

process multiqc_global {
    tag "multiqc_global"
    publishDir { "${params.output}" }, mode: 'copy'

    input:
        val  version
        val  kraken_db_name
        val  blast16s_db_date
        val  plasmidfinder_db
        path multiqc_config, stageAs: 'multiqc_config.template.yaml'
        path custom_logo
        path custom_css
        path nf_config
        path mqc_tables
        path fastqc_raw
        path fastqc_clean
        path quast_reports, stageAs: 'quast???/*'
        path prokka_txt,   stageAs: 'prokka/*'

    output:
        path("sanibel_report.html"), emit: report

    script:
    """
    {
      echo "# id: 'sanibel_versions'"
      echo "# section_name: 'Software Versions'"
      echo "# description: 'Tool versions from the container tags pinned in nextflow.config.'"
      echo "# plot_type: 'table'"
      echo "# pconfig:"
      echo "#     id: 'sanibel_versions_table'"
      echo "#     col1_header: 'Software'"
      echo "#     no_violin: true"
      echo "#     rows_are_samples: false"
      echo "# headers:"
      echo "#     Version:"
      echo "#         scale: false"
      echo "#         format: '{}'"
      printf 'Software\\tVersion\\n'
      grep -hoE "staphb/[^']+" ${nf_config} \\
        | sed -E 's#staphb/([^:]+):(.+)#\\1\\t\\2#' \\
        | sort -u
      printf 'Kraken2 database\\t%s\\n' '${kraken_db_name}'
      printf 'NCBI 16S rRNA database\\t%s\\n' '${blast16s_db_date}'
      printf 'PlasmidFinder database\\t%s\\n' '${plasmidfinder_db}'
    } > sanibel_versions_mqc.tsv

    sed 's/@SANIBEL_VERSION@/${version}/' ${multiqc_config} > multiqc_config.yaml

    multiqc . \\
        -c multiqc_config.yaml \\
        --filename sanibel_report.html \\
        --interactive
    """
}
