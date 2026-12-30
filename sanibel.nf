#!/usr/bin/env nextflow

/*
  Sanibel Pipeline (named after Sanibel Island in southwest Florida)
  Florida's BPHL Nextflow pipeline for Bacterial WGS Analysis
  Authors: Sarah Schemedes, Yibo Dong, Arnold Rodriguez, Molly Mitchell
  Email: bphl-sebioinformatics@flhealth.gov 
*/

include { fastqc }                from './modules/fastqc.nf'
include { trimmomatic }           from './modules/trimmomatic.nf'
include { bbtools_adapters }      from './modules/bbtools.nf'
include { bbtools_phix }          from './modules/bbtools.nf'
include { fastqc2 }               from './modules/fastqc2.nf'
include { multiqc }               from './modules/multiqc.nf'
include { multiqc_global }        from './modules/multiqc.nf'
include { mash }                  from './modules/mash.nf'
include { unicycler }             from './modules/unicycler.nf'
include { kraken }                from './modules/kraken.nf'
include { quast }                 from './modules/quast.nf'
include { parse_assembly }        from './modules/parse_assembly.nf'
include { readssum }              from './modules/readssum.nf'
include { prokka }                from './modules/prokka.nf'
include { amrfinder }             from './modules/amrfinder.nf'
include { mlst }                  from './modules/mlst.nf'
include { pmga }                  from './modules/pmga.nf'
include { download_16s_db }       from './modules/blast_16s.nf'
include { blast_16s }             from './modules/blast_16s.nf'
include { aggregate_species_id }  from './modules/aggregate_species_id.nf'
include { build_candidates }      from './modules/build_candidates.nf'
include { candidate_references }  from './modules/candidate_references.nf'
include { skani }                 from './modules/skani.nf'
include { resolve_ec_shigella }   from './modules/resolve_ec_shigella.nf'
include { legsta }                from './modules/legsta.nf'
include { kleborate }             from './modules/kleborate.nf'
include { shigatyper }            from './modules/shigatyper.nf'
include { emm_typing }            from './modules/emm_typing.nf'
include { seqsero2 }              from './modules/seqsero2.nf'
include { serotypefinder }        from './modules/serotypefinder.nf'
include { plasmidfinder }         from './modules/plasmidfinder.nf'
include { seroba }                from './modules/seroba.nf'
include { pasty }                 from './modules/pasty.nf'
include { kaptive as kaptive_ab } from './modules/kaptive.nf'
include { kaptive as kaptive_vp } from './modules/kaptive.nf'
include { lissero }               from './modules/lissero.nf'
include { summary_report }        from './modules/summary_report.nf'

def rebind(ch, metaCh) {
    ch.map  { meta, x -> [ meta.id, x ] }
      .join(metaCh)
      .map  { _id, x, emeta -> [ emeta, x ] }
}

def inComplex(meta) {
    meta.species == 'Escherichia_coli' || meta.genus == 'Shigella'
}

workflow {
    if ( !params.input || !params.output )
        error "Set input and output in params.yaml, or pass -params-file params.yaml"
    file(params.kraken_db, checkIfExists: true)

    log.info """
    Sanibel — Bacterial WGS Analysis Pipeline
    ==========================================================================
    version     : ${workflow.manifest.version}
    input dir   : ${params.input}
    output dir  : ${params.output}
    kraken db   : ${params.kraken_db}
    ==========================================================================
    """

    // FASTQ Input channel
    ch_reads = channel.fromFilePairs(
        ["${params.input}/*_{1,2}.fastq.gz",
         "${params.input}/*_R{1,2}_*.fastq.gz",
         "${params.input}/*_R{1,2}.fastq.gz"],
        checkIfExists: false
    )
    .map { id, files ->
        def illumina = files[0].name ==~ /.*_R[12]_\d+\.fastq\.gz/
        def clean_id = illumina ? id.replaceAll(/_S\d+(_L\d+)?$/, '') : id
        def meta = [ id: clean_id, single_end: false ]
        [ meta, files ]
    }
    .toList()
    .flatMap { pairs ->
        def dups = pairs.groupBy { pair -> pair[0].id }.findAll { _id, group -> group.size() > 1 }
        if ( dups )
            error "Duplicate sample IDs in ${params.input}, rename or merge these files: " +
                  dups.collect { id, group -> "${id} (${group.collect { pair -> pair[1].collect { f -> f.name } }.flatten().join(', ')})" }.join('; ')
        pairs
    }
    .ifEmpty { error "No FASTQ pairs found in ${params.input}" }

    ch_mlst_schemes        = channel.value(file("${projectDir}/assets/mlst_schemes.tsv", checkIfExists: true))
    ch_amrfinder_organisms = channel.value(file("${projectDir}/assets/amrfinder_organisms.tsv", checkIfExists: true))

    kleborate_presets = file("${projectDir}/assets/kleborate_presets.tsv", checkIfExists: true)
        .readLines()
        .findAll { line -> line.trim() && !line.startsWith('#') }
        .collectEntries { line -> def (sp, p) = line.split('\t'); [(sp): p] }

    // QC & read preprocessing
    ch_fastqc  = fastqc(ch_reads)
    ch_trimmed = trimmomatic(ch_reads)
    ch_adaptertrim = bbtools_adapters(ch_trimmed.reads)
    ch_clean       = bbtools_phix(ch_adaptertrim.reads)
    ch_fastqc2 = fastqc2(ch_clean.reads)

    // Per-sample MultiQC (raw and clean FastQC reports)
    multiqc(
        ch_fastqc.report
            .join(ch_fastqc2.report, by: 0)
            .map { meta, raw_reports, clean_reports -> [ meta, raw_reports + clean_reports ] }
    )

    // Species ID, assembly and read classification
    ch_mash     = mash(ch_clean.reads)
    ch_assembly = unicycler(ch_clean.reads)
    ch_kraken   = kraken(ch_clean.reads)
    ch_quast    = quast(ch_assembly.assembly)

    // Assembly statistics
    ch_parse_assembly = parse_assembly(
        ch_mash.distances
            .join(ch_quast.report, by: 0)
    )

    // Meta + assembly stats channel
    ch_stats = ch_parse_assembly
        .map { meta, stats ->
            def fields = stats.text.trim().split(',')
            def size   = fields[8].isLong() ? fields[8].toLong() : 0
            if (!size) log.warn "${meta.id}: QUAST reported no assembly length, reporting it as FAIL: no assembly"
            def enriched_meta = meta + [
                mash_genus:   fields[0],
                mash_species: fields[0] + '_' + fields[1],
                genome_size:  size
            ]
            [ enriched_meta, stats ]
        }
        .filter { meta, _stats -> meta.genome_size > 0 }

    // Meta channel keyed by sample ID
    ch_meta_by_id = ch_stats.map { meta, _stats -> [ meta.id, meta ] }

    // Rebind clean reads and assembly with enriched meta
    ch_clean_enriched    = rebind(ch_clean.reads,       ch_meta_by_id)
    ch_assembly_enriched = rebind(ch_assembly.assembly, ch_meta_by_id)

    // Read metrics
    ch_readssum = readssum(ch_clean_enriched)

    // Kraken output with enriched meta
    ch_kraken_enriched = rebind(ch_kraken.out, ch_meta_by_id)

    // 16S BLAST (DB downloaded once, cached via storeDir)
    ch_16s_db    = download_16s_db().db
    ch_blast_16s = blast_16s(ch_assembly_enriched, ch_16s_db)

    // Kraken and 16S keyed by sample id
    ch_kraken_by_id = ch_kraken.out.map       { meta, r -> [ meta.id, r ] }
    ch_blast_by_id  = ch_blast_16s.result.map { meta, r -> [ meta.id, r ] }

    // 2-of-3 species vote (Mash + Kraken2 + 16S BLAST)
    aggregate_species_id(
        ch_stats.map { meta, stats -> [ meta.id, meta, stats ] }
            .join(ch_kraken_by_id)
            .join(ch_blast_by_id)
            .map { _id, emeta, stats, kreport, blast -> [ emeta, stats, kreport, blast ] }
    )

    // Build candidate species pool from all tools
    ch_pool = build_candidates(
        ch_mash.distances
            .map  { meta, d -> [ meta.id, d ] }
            .join(ch_kraken_by_id)
            .join(ch_blast_by_id)
            .join(ch_meta_by_id)
            .map  { _id, distances, kreport, blast, emeta -> [ emeta, distances, kreport, blast ] }
    )

    // Download reference genomes per candidate in the pool
    ch_refs = candidate_references(ch_pool.pool)

    // Multi-reference ANI confirmation with skani
    ch_skani = skani(
        ch_assembly_enriched
            .map  { meta, asm -> [ meta.id, asm ] }
            .join(ch_refs.references.map { meta, d -> [ meta.id, d ] })
            .join(ch_meta_by_id)
            .map  { _id, asm, refs_dir, emeta -> [ emeta, asm, refs_dir ] }
    )

    // skani's top hit drives the species-specific analyses; species_confirmed records whether it cleared 95/50
    ch_meta_prov = ch_meta_by_id
        .join(ch_skani.species.map   { meta, f -> [ meta.id, f.text.trim() ] }, remainder: true)
        .join(ch_skani.confirmed.map { meta, f -> [ meta.id, f.text.trim() ] }, remainder: true)
        .map { id, meta, sp, conf ->
            def species = sp ?: 'Unknown'
            def genus   = sp ? sp.tokenize('_')[0] : 'Unknown'
            [ id, meta + [ species: species, genus: genus, species_confirmed: conf == 'yes' ] ]
        }

    // ANI cannot separate E. coli from Shigella, so ShigaTyper picks the genus for that complex
    ch_complex     = ch_meta_prov.filter { _id, meta ->  inComplex(meta) }
    ch_non_complex = ch_meta_prov.filter { _id, meta -> !inComplex(meta) }

    ch_clean_complex = rebind(ch_clean_enriched, ch_complex)
    ch_shigatyper    = shigatyper(ch_clean_complex)
    serotypefinder(ch_clean_complex)

    ch_resolved = resolve_ec_shigella(
        ch_skani.result.map { meta, f -> [ meta.id, f ] }
            .join(ch_shigatyper.result.map { meta, f -> [ meta.id, f ] })
            .join(ch_complex)
            .map { _id, skani_tsv, shigatyper_txt, emeta -> [ emeta, skani_tsv, shigatyper_txt ] }
    )

    ch_meta_typed = ch_non_complex.mix(
        ch_complex
            .join(ch_resolved.resolved.map { meta, f -> [ meta.id, f.text.trim() ] }, remainder: true)
            .map { id, meta, sp ->
                sp ? [ id, meta + [ species: sp, genus: sp.tokenize('_')[0] ] ] : [ id, meta ]
            }
    )

    // Rebind the channels the typing modules use
    ch_assembly_typed = rebind(ch_assembly_enriched, ch_meta_typed)
    ch_clean_typed    = rebind(ch_clean_enriched,    ch_meta_typed)

    // Annotation and MLST
    ch_prokka     = prokka(ch_assembly_typed)
    ch_mlst       = mlst(ch_assembly_typed, ch_mlst_schemes)
    ch_amrfinder  = amrfinder(ch_assembly_typed, ch_amrfinder_organisms)

    // PMGA
    ch_pmga = pmga(
        ch_assembly_typed
            .filter { meta, _a -> meta.species in ['Neisseria_meningitidis', 'Haemophilus_influenzae'] }
            .join(ch_mlst.out, by: 0)
    )

    // Species-specific analyses
    legsta(ch_assembly_typed.filter      { meta, _a -> meta.species == 'Legionella_pneumophila' })
    kleborate(
        ch_assembly_typed
            .map    { meta, a  -> [ meta + [kleborate_preset: kleborate_presets[meta.species?.tokenize('_')?.take(2)?.join('_')]], a ] }
            .filter { meta, _a -> meta.kleborate_preset }
    )
    emm_typing(ch_clean_typed.filter     { meta, _r -> meta.species in ['Streptococcus_pyogenes', 'Streptococcus_dysgalactiae'] })
    seqsero2(ch_clean_typed.filter       { meta, _r -> meta.genus   == 'Salmonella' })
    ch_plasmidfinder = plasmidfinder(ch_clean_enriched)
    seroba(ch_clean_typed.filter         { meta, _r -> meta.species == 'Streptococcus_pneumoniae' })
    pasty(ch_assembly_typed.filter       { meta, _a -> meta.species == 'Pseudomonas_aeruginosa' })
    kaptive_ab(ch_assembly_typed.filter  { meta, _a -> meta.species == 'Acinetobacter_baumannii' }, 'ab')
    kaptive_vp(ch_assembly_typed.filter  { meta, _a -> meta.species == 'Vibrio_parahaemolyticus' }, 'vp')
    lissero(ch_assembly_typed.filter     { meta, _a -> meta.species == 'Listeria_monocytogenes' })

    ch_serotypes =
        legsta.out.result
            .mix(kleborate.out.result, shigatyper.out.result, emm_typing.out.result,
                 seqsero2.out.result, serotypefinder.out.result, seroba.out.result,
                 pasty.out.result, kaptive_ab.out.result, kaptive_vp.out.result,
                 lissero.out.result)
            .map { _meta, f -> f }
            .collect()
            .ifEmpty([])

    ch_summary = summary_report(
        ch_reads.map { meta, _files -> meta.id }.collect(),
        ch_serotypes,
        ch_stats.map { _meta, stats -> stats }.collect().ifEmpty([]),
        ch_readssum.out.map         { _meta, rm   -> rm   }.collect().ifEmpty([]),
        ch_prokka.cds_txt.map       { _meta, ptxt -> ptxt }.collect().ifEmpty([]),
        ch_mlst.out.mix(ch_mlst.cc).map { _meta, mlst_file -> mlst_file }.collect().ifEmpty([]),
        ch_kraken_enriched.map      { _meta, kr   -> kr   }.collect().ifEmpty([]),
        ch_pmga.out.map             { _meta, pmga_file -> pmga_file }.collect().ifEmpty([]),
        ch_skani.result.map         { _meta, f -> f }.collect().ifEmpty([]),
        ch_resolved.resolved.map    { _meta, f -> f }.collect().ifEmpty([]),
        ch_blast_16s.result.map     { _meta, f -> f }.collect().ifEmpty([]),
        ch_amrfinder.out.map        { _meta, f, org -> [ f, org ] }.collect().ifEmpty([])
    )

    // Run-level interactive MultiQC across all samples
    multiqc_global(
        channel.value(workflow.manifest.version),
        channel.value(file(params.kraken_db).name),
        ch_16s_db.map { db ->
            def v = db.resolve('VERSION')
            v.exists() ? "downloaded ${v.readLines()[0]}" : 'not recorded, delete the 16S DB directory to refresh'
        },
        ch_plasmidfinder.db_version.map { f -> f.text.trim() ?: 'not recorded' }.first().ifEmpty('not recorded'),
        channel.value(file("${projectDir}/assets/multiqc_config.yaml",         checkIfExists: true)),
        channel.value(file("${projectDir}/assets/sanibel_pipeline_logo_v2.png", checkIfExists: true)),
        channel.value(file("${projectDir}/assets/sanibel_report.css",           checkIfExists: true)),
        channel.value(file("${projectDir}/nextflow.config",                     checkIfExists: true)),
        ch_summary.mqc_tables.ifEmpty([]),
        ch_fastqc.report.map  { _meta, f -> f }.collect().ifEmpty([]),
        ch_fastqc2.report.map { _meta, f -> f }.collect().ifEmpty([]),
        ch_quast.report.map   { _meta, f -> f }.collect().ifEmpty([]),
        ch_prokka.cds_txt.map { _meta, f -> f }.collect().ifEmpty([])
    )

    ch_summary.summary
        .subscribe { rpt ->
            def rows        = rpt.readLines('UTF-16').drop(1).collect { row -> row.split('\t') }
            def unassembled = rows.count { f -> f[3] == 'FAIL: no assembly' }
            def no_species  = rows.count { f -> f[1] == 'No data' && f[3] != 'FAIL: no assembly' }
            log.info "samples reported: ${rows.size()}, run record: ${params.output}/pipeline_info/"
            if ( unassembled )
                log.warn "${unassembled} sample(s) did not assemble, reported as FAIL: no assembly, " +
                         "see pipeline_info/trace.txt"
            if ( no_species )
                log.warn "${no_species} assembled sample(s) have no species ID (species_id_qc No data), " +
                         "see pipeline_info/trace.txt for IGNORED tasks"
        }
}
