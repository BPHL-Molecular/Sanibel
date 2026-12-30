# Changelog

All notable changes to Sanibel are documented in this file.

---

## [2.1.0] - 2026-12-30

### Nextflow 26 support
- `modules/*.nf`: dynamic `publishDir` directives rewritten as closures for the v2 strict parser.
- `sanibel.sh`: loads the default `nextflow` module instead of pinning `nextflow/25.10.4`.
- Parameters are set via `-params-file`.

### Species identification
Candidate pool plus skani ANI replaces the Kraken2/Mash agreement heuristic.

- `modules/blast_16s.nf`: NCBI `16S_ribosomal_RNA` megablast per assembly, `perc_identity` 97.
- 16S ID (vote, candidate pool, summary): hits count at 400 bp and 98.7% identity, full-length (1400 bp+) hits rank first, then identity, then bitscore; genus only, tied genera joined (`Escherichia/Shigella sp.`). Contamination keeps 99% over 1400 bp.
- `bin/build_candidate_pool.py`: ranked pool, each tool's top 3 seeded, capped at 15; Kraken2 needs 10+ clade reads. Names with no species epithet (`Genus sp.`, genus-only Mash references) are left out.
- `modules/candidate_references.nf`: 5 RefSeq genomes per candidate plus the Mash sketch representative. A failed taxon lookup still tries the Mash representative and the NCBI reference genome; a candidate counts as failed only when none of them downloads.
- `modules/candidate_references.nf`: a top-3 candidate with no genome fails the task, which retries twice; on the last attempt skani runs on the genomes that did download. A sample with no genomes at all is skipped, not ended, and reported with `species_id_qc` `No data`.
- `modules/skani.nf`: species call requires ANI >= 95 and alignment fraction >= 50.
- `modules/skani.nf`, `bin/sanibel_taxonomy.py`: the top hit ranks references at 50% alignment fraction or better first, then ANI, then alignment fraction, then name, so the reference named for a sample is the same on every run.
- `bin/summary_report.py`, `bin/aggregate_species_id.py`: `kraken2_species`, `kraken2_percent` and the 2-of-3 vote take the species with the most clade reads, not the first species line of the report.
- `modules/skani.nf`: `_skani_species.txt` always carries the top hit, and the new `_skani_confirmed.txt` records whether it cleared 95 / 50. `meta.species` is `Unknown` only when skani returned no reference at all, so a sample that fails the thresholds is still typed and reported; `species_id_qc` is where the failure is expressed.
- `bin/summary_report.py`: `skani_species` is skani's best reference. The 16S top hit is not a report column; the BLAST table is published to `<sample>/blast_16s/` and the same top hit appears in the `candidate_species.txt` evidence.
- `bin/sanibel_taxonomy.py` (new): shared synonymous-genus table and 16S contamination logic.
- Contamination reported once in `sum_report.txt`, against the skani genus; `SYNONYMOUS_PAIRS` suppresses 16S-indistinguishable pairs and genera the NCBI 16S database still labels with a pre-reclassification name (*Bacillus* with *Cytobacillus*, *Peribacillus* and the other split genera; *Clostridium* with *Clostridioides*; *Brucella* with *Ochrobactrum*; *Burkholderia* with *Paraburkholderia* and *Caballeronia*; *Pseudomonas* with *Stutzerimonas*; *Cutibacterium* with *Propionibacterium*; *Lactobacillus* with its split genera).
- `contamination_flag` flags any contig whose full-length 16S (≥1400 bp, ≥99% identity) belongs to a foreign genus, a single contig included. It reads `Species not confirmed` when `species_id_qc` is `INCONCLUSIVE`, `NO ID` or `No data`. `No data` means the 16S BLAST output is missing. Only `Possible contamination` fails `assembly_qc`.
- `candidate_species.txt`: 2-of-3 vote review record published to `<sample>/candidate_species/`, the confidence-based call to read when `species_id_qc` is `INCONCLUSIVE` or `NO ID`; does not feed the summary report.
- `nextflow.config`: Mash pinned to `staphb/mash:2.3-RefSeqProkv235` (2026 RefSeq sketch).
- `modules/mash.nf`: top 50 distances, artifact renamed `*_mash_distances.tab`.

### Escherichia and Shigella
ANI cannot separate the complex, so ShigaTyper picks the genus and skani names the species.

- `sanibel.nf`: `inComplex` selects `Escherichia_coli` or genus `Shigella`; both `shigatyper` and `serotypefinder` run on every selected sample.
- `bin/resolve_ec_shigella.py` (new): ShigaTyper's prediction sets the genus, then the highest-ANI skani row passing 95/50 sets the species: the named species when ShigaTyper gives one, otherwise any species in the resolved genus. When no such row passes, the sample is left unresolved and `species_id_qc` reads `REVIEW (E. coli/Shigella unresolved)`.
- `bin/build_candidate_pool.py`: a pool holding *E. coli* or any *Shigella* gets every missing complex member (*E. coli*, *S. sonnei*, *S. flexneri*, *S. boydii*, *S. dysenteriae*) added past the 15 cap, so the species ShigaTyper names has its own skani ANI. Up to 4 extra candidates (about 24 genomes) per such sample.
- `bin/summary_report.py`: `skani_species`, `skani_ani`, `skani_align_fraction` and `skani_reference` all describe the resolved row; the resolved genus orders the two serotype parsers.
- Unrecognized or missing ShigaTyper predictions leave the skani call untouched.

### Report columns
- New: `skani_species`, `skani_ani`, `skani_align_fraction`, `skani_reference`, `contamination_flag`.
- The skani columns follow the three QC columns, ahead of the Mash and Kraken2 evidence.
- `species_id_qc` (col 2): `CONFIRMED` at 95% ANI or better, `REVIEW (borderline ANI)` from 94 up to 95, `REVIEW (E. coli/Shigella unresolved)`, `REVIEW (mixed sample)` when a `CONFIRMED` sample also carries a contamination flag, `INCONCLUSIVE (ANI < 94%)` below the review band, `NO ID (AF < 50%)` when aligned fraction is under 50, `NO ID (ANI < 80%)` when no reference reached skani's screen, and `No data` when skani did not run. `CONFIRMED` rather than `PASS`, so the column is not confused with `assembly_qc`.
- `assembly_qc` (col 4): `PASS` / `Warning:` / `FAIL:` from coverage, contigs, N50 and contamination. A FAIL lists every failing reason, such as `FAIL: coverage <40x; contamination`.
- `mlst_scheme` and `mlst_st` read `No data` when MLST is turned off for the species (`none` in `assets/mlst_schemes.tsv`) or the species is `Unknown`; `Not detected` is kept for a scheme that ran and found no match.
- `assets/mlst_schemes.tsv`: *V. parahaemolyticus* is typed with `vparahaemolyticus` only; `mlst` autodetect can tie it with the 4-locus `vibrio` scheme and report a different ST.
- `assets/mlst_schemes.tsv`: *K. aerogenes* uses `kaerogenes`; *K. michiganensis*, *K. grimontii*, *K. pasteurii*, *K. huaxiensis* and *K. spallanzanii* use `koxytoca` with *K. oxytoca*.
- `serotype` carries the clonal complex in parentheses for *N. meningitidis* only, read from the `clonal_complex` column of the `neisseria` PubMLST profile table: `W (CC11)`, `C (CC11)`. `ST-11 complex` is shortened to `CC11`; a value in any other shape is printed verbatim. The complex is appended whenever the ST has one, so a sample with no serogroup reads `Not detected (CC11)`.
- `serotype` reads `Not applicable` for a species with no serotyping module and `No data` when a module should have run and left no output.
- Kaptive types that read `unknown (<locus>)` are dropped, leaving the locus alone: `KL18` rather than `KL18(unknown (KL18))`.
- A sample that did not assemble still gets a `sum_report.txt` row: `assembly_qc` is `FAIL: no assembly` and every other cell is `No data`.
- Kraken2 columns renamed `kraken2_species` / `kraken2_percent`; output moved to `<sample>/kraken2/`.
- QC thresholds are hardcoded constants, not `nextflow.config` params.
- Multi-value cells use `;` as the separator in both text reports; no cell contains a comma. Affects `serotype` for Salmonella, Legionella and Listeria, and the AMR gene and subclass lists. The interactive report keeps comma-separated lists.
- Both text reports are written as UTF-16LE with a BOM and CRLF line endings, so Excel splits columns on open and keeps non-ASCII values such as `OL2α.1`. Read them on the command line with `iconv -f UTF-16 -t UTF-8`, or in pandas with `encoding='utf-16'`.

### AMR report
AMR results live in their own file rather than as trailing columns of the standard report.

- `amr_report.txt` (new): `sampleID`, `carbapenemase_target`, `amr_genes`, `amr_point_mutations`, `amr_subclass`. Samples with no detected genes or mutations have `None` in those columns. Samples that did not assemble have `No data` in every column.
- `modules/amrfinder.nf`: runs after species ID and passes `-O` when the ID cleared the skani thresholds and `assets/amrfinder_organisms.tsv` maps the species (or its genus) to an AMRFinderPlus organism. An unconfirmed ID runs without `-O`, because the organism drives the point-mutation screen against that organism's reference alleles. Shigella runs as `Escherichia`, the *K. pneumoniae* and *K. oxytoca* species complexes as `Klebsiella_pneumoniae` and `Klebsiella_oxytoca`, only *C. jejuni*/*C. coli* as `Campylobacter`, and *E. hormaechei* and *S. sarumanii* as their complex relatives `Enterobacter_cloacae` and `Serratia_marcescens`. Other species run without `-O`.
- `amr_point_mutations` lists point mutations (AMRFinderPlus `POINT` subtypes) apart from `amr_genes`. It reads `No data` when no `-O` organism was passed, because mutations were not screened.
- `carbapenemase_target` lists the matched carbapenemase gene symbols, such as `blaKPC-3, blaNDM-1`, or `None`. Targets are VIM, KPC, IMP, NDM and the OXA-48 family carbapenemases. The OXA-48 family list is fixed to AMRFinderPlus database `2026-03-24.1`: the 28 alleles with subclass `CARBAPENEM`, the family-level hit `blaOXA-48_fam` (an unnamed or partial OXA-48 family gene), and OXA-1038 and OXA-1039, which NCBI names carbapenem-hydrolyzing but classes as `CEPHALOSPORIN`. Extended-spectrum members such as OXA-163, OXA-247 and OXA-405 are not targets. Rebuild the list from `ReferenceGeneHierarchy.txt` when the AMRFinderPlus image changes. Any target gene turns the cell red in the interactive report. `None` does not exclude other carbapenemases, such as OXA-23, OXA-24 or OXA-58 in *Acinetobacter*; the README and the interactive report say so.
- `sum_report.txt` drops the AMR columns, leaving 27 columns.
- The interactive report's AMR table uses the same column order with `amr_gene_count` between `carbapenemase_target` and `amr_genes`.
- `modules/summary_report.nf`: publish pattern widened to `*report.txt`.

### Interactive report
General Statistics reports raw and clean read metrics side by side.

- `assets/multiqc_config.yaml`: second `fastqc` module instance anchored `fastqc_raw`, filtered to `*_original_fastqc.zip` (the clean instance to `*_clean_fastqc.zip`). All twelve of its sections are removed, so it contributes general-statistics columns only.
- Sequence count, GC and median read length are forced visible for both instances. `median_sequence_length` hides itself when every sample falls within 10 bp, which is why it never appeared before.
- `modules/fastqc.nf`: raw reads are linked to `<id>_R{1,2}.fastq.gz` before FastQC runs. MultiQC names samples from the `Filename` recorded inside `fastqc_data.txt`, so raw and clean have to share a stem to land on one row.
- `modules/multiqc.nf`: `multiqc_global` builds the report from the FastQC, QUAST and Prokka outputs and the summary tables staged into its work directory. It no longer scans or writes into the output directory.
- Raw FastQC artifacts renamed `<id>_R{1,2}_original_fastqc.*`, previously `<id>_{1,2}_original_fastqc.*`.

### Reliability
- `summary_report` takes the serotyper results as staged inputs. It no longer reads them from the output directory, which Nextflow publishes asynchronously.
- `sanibel.nf`: an input directory with no FASTQ pairs stops the run with an error. A missing `input`, `output` or Kraken2 database path stops it before any task starts. Names of the form `SAMPLE_R1.fastq.gz` are matched.
- `sanibel.nf`: PMGA runs only for *N. meningitidis* and *H. influenzae*, the two species whose result the report reads.
- `nextflow.config`: `manifest.nextflowVersion` requires 23.04 or later. `.gitignore` excludes run output, `work/`, `.nextflow*` and `db/`.
- `sanibel.nf`: two FASTQ pairs that resolve to the same sample ID, such as lanes `L001` and `L002` of one sample, stop the run before any task starts, with an error listing the files. Illumina names without a lane (`SAMPLE_S1_R1_001.fastq.gz`) now drop the `_S1` suffix too; simplified names are left unchanged.
- `nextflow.config`: container names drop the `docker://` prefix, which the Docker engine does not accept; Apptainer and Singularity add it themselves. The `emm_typing` bind mount moved into the `apptainer`, `singularity` and `docker` profiles.
- `nextflow.config`: `unicycler` uses `errorStrategy = 'ignore'`, so a sample that cannot be assembled is reported as `FAIL: no assembly` instead of ending the run.
- `modules/unicycler.nf`: an assembly with no contigs fails the task rather than passing an empty FASTA to QUAST.
- `sanibel.nf`: a sample whose QUAST report carries no usable assembly length skips downstream analysis with a warning, keeping `readssum` from dividing by a zero genome size, and is reported as `FAIL: no assembly`.
- `sanibel.nf`: the run summary warns with the count of `FAIL: no assembly` samples, and with the count of assembled samples whose `species_id_qc` is `No data` because species ID did not complete.
- `nextflow.config`: `manifest.version` holds the release version. The startup banner prints it and the interactive report header reads it at run time.

### Output
- `modules/candidate_references.nf`: reference genomes no longer published; accession manifest published instead.
- `modules/skani.nf`: publishes only `_skani.tsv`.
- `modules/mlst.nf` and `modules/amrfinder.nf`: publish only `<id>.mlst` and `<id>_amrfinderplus_report.tsv`. `<id>_mlst_cc.txt` and `<id>_amrfinder_organism.txt` are staged into the summary report without being copied to the output folder.
- `modules/kleborate.nf`: publishes only the per-sample `<id>_kleborate_*_output.txt` copies. `kleborate/` previously held each report twice, once under `kleborate_out/` as well.
- `modules/plasmidfinder.nf`: publishes `<id>_plasmidfinder.json`, the PlasmidFinder result, which the tool writes to the working directory and not to its `-o` directory. `plasmidfinder/` previously held only the KMA intermediates from `-o` and none of the results. Nothing reads it into `sum_report.txt` or `amr_report.txt`.
- `modules/blast_16s.nf`: the 16S database download writes `VERSION` (download date, then `blastdbcmd -info`). The interactive report's Software Versions table lists the Kraken2 database name, the 16S download date and the PlasmidFinder database version read from `<id>_plasmidfinder.json`; a 16S database downloaded before this change reads `not recorded`.
- Trimmomatic and adapter-trimmed reads are not published; `bbtools/` keeps the clean reads and both stats files.
- Serotyper results are named per sample: `<id>_legsta.txt`, `<id>_lissero.txt`, `<id>_shigatyper.txt` and `<id>_emm_typing.txt` replace `legsta_output.txt`, `lissero_output.txt`, `shigatyper_output.txt` and `groupAstrep_result.txt`. SerotypeFinder, SeroBA, SeqSero2 and Kleborate also publish a `<id>_<tool>` copy of the file the report reads.
- `modules/readssum.nf`: read metrics come from `seqkit stats` instead of lyveset, without writing a shuffled copy of the reads. `avg_read_qual` is SeqKit's `AvgQual`, the mean error probability converted back to a Phred score, so it reads lower than the old arithmetic mean.
- Trimmomatic no longer writes a per-read trim log, and Kraken2 discards its per-read output.

### Added
- `modules/lissero.nf`: LisSero serogroup typing for *Listeria monocytogenes*, populating the `serotype` column.

### Maintenance
- `bin/sanibel_taxonomy.py`: single home for the shared 16S/Kraken parsers, thresholds, accession regex and `genus_of`.
- `modules/kaptive.nf` (new): parameterized module replacing `kaptive_ab.nf` / `kaptive_vp.nf`.
- `bin/summary_report.py`: collapsed the three duplicated standard-row blocks into one.
- `bin/build_candidate_pool.py`: dropped the unused `sample_id` argument.
- `sanibel.nf`: added a `rebind()` helper for the repeated re-key / join idiom.
- `nextflow.config`: process-level `cpus` / `memory` defaults.
- `bin/sanibel_taxonomy.py`: `read_skani_rows()` and the skani ANI / align fraction cutoffs, shared by `resolve_ec_shigella.py` and `summary_report.py`.
- `bin/summary_report.py`: one `amr_row()` builds the AMR rows for `amr_report.txt` and the interactive report.
- `bin/summary_report.py`: one `get_kaptive_serotype()` parses both the *A. baumannii* and the *V. parahaemolyticus* Kaptive results.
- `modules/bbtools.nf`: the adapter and PhiX stats outputs drop their unused `emit` names; both files are still published.
- `sanibel.nf`: dropped the deprecated `nextflow.enable.dsl` flag.

### Removed
BMGAP2 is no longer integrated. CDC no longer maintains it and is developing BMGAP3, so its results risk falling behind or being wrong.

- `bmgap2_amr`, `bmgap2_locusextractor` and `bmgap2_bmscan` modules, their `bin/run_bmgap2_*.py` scripts and `bin/bmgap2_helpers.py`.
- `nm_sum_report.txt` and `hi_sum_report.txt`. PMGA still fills `serotype` in `sum_report.txt` for *N. meningitidis* and *H. influenzae*.
- `params.bmgap2_db`, the `bmgap2_*` process settings, the PubMLST *H. influenzae* clonal-complex table download, `docs/bmgap2-reports.md` and `licenses/BMGAP2_LICENSE`.
- `environment.yaml`. The host scripts in `bin/` need only python3, which `sanibel.sh` loads with `module load python3`.

---

## [2.0.1] — 2026-06-19

### Improvements
- **`environment.yaml`** — Added conda environment file for reproducible setup via `conda env create -f environment.yaml`; replaces the manual package-list install command.
- **`sanibel.sh`** — Pinned Nextflow module to `nextflow/25.10.4`; Nextflow ≥ 26.0 is not supported due to DSL2 breaking changes.
- **`sanibel.sh`** — Removed `./cache` from the cleanup line; `NXF_APPTAINER_CACHEDIR` is now the single persistent cache location.

### README
- Added Nextflow version constraint warning: ≥ 26.0 not supported.
- Added git clone step to setup instructions.
- Added Kraken2 and BMGAP2 setup section for non-Florida-BPHL users.
- Generalized "HiPerGator" language to "Florida BPHL" throughout.
- Changed mermaid flowchart direction from left-right to top-down.

---

## [2.0.0] — 2026-05-04

### Bug Fixes
- **`bin/parse_assembly.py`** — Fixed parsing of MASH reference IDs containing two `-.-` separators (e.g. some *Listeria monocytogenes* RefSeq entries: `...-PRJNA224116-.-GCF_000307085.1-.-Listeria_monocytogenes_...`). The previous `split('-.-', 1)` produced a wrong accession (`PRJNA224116`) and a malformed genus (`GCF`). The fix splits on all `-.-` occurrences and selects `segs[-2]`/`segs[-1]` as accession/organism for entries with ≥ 3 segments.
- **`bin/parse_assembly.py`** — Fixed genus/species extraction for reference organisms whose names begin with an underscore (e.g. `_Cellvibrio_japonicus`). Empty strings produced by leading underscores are now filtered out before indexing the parts list.
- **`summary_report.py`** — Added missing `get_vibrio_serotype()` implementation; *Vibrio parahaemolyticus* serotype from Kaptive VP was previously never reported in `sum_report.txt`.
- **`summary_report.py`** — Fixed NM/HI summary report column order: `bmgap2_species`, `bmgap2_mlst_st`, `bmgap2_mlst_cc`, and `serotype_notes` now precede `nm_serogroup`/`hi_serotype` and `predicted_resistance`.
- **`bin/run_bmgap2_locusextractor.py`** — Fixed `PermissionError` on `allele_reference.txt` caused by file ownership after BMGAP2 refactor; resolved on HiPerGator with `chmod g+rw`.
- **`kaptive_ab`** — Fixed command for Kaptive v3: executable renamed from `kaptive.py` to `kaptive`; replaced file-path DB arguments with built-in keywords `ab_k` and `ab_o`.
- **`emm_typing`** — Fixed EMBOSS library conflict preventing execution. Added `containerOptions "--bind ${task.workDir}:/EMBOSS-6.6.0/emboss/.libs"`.
- **`sanibel.nf`** — Fixed `_` reserved identifier in two closures (renamed to `_id` / `_ids`).
- **`sanibel.nf`** — Fixed `mash_species` Groovy GString assignment that caused all species-specific `.filter {}` comparisons to return `false`. Changed to plain String concatenation (`fields[0] + '_' + fields[1]`). Affected modules: `emm_typing`, `seroba`, `pasty`, `kaptive_ab`, `kaptive_vp`, `serotypefinder`.
- **`summary_report.py`** — MLST `-` values now normalised to `Not detected`.
- **`summary_report.py`** — LocusExtractor CSV parser now prefers prokka-annotated rows for complete antigen ORF data.
- **`summary_report.py`** — `normalize_le_value()` extended to handle `Incomplete ORF`, `New-BLASTonly`, and `New-PCR` result strings.
- **`summary_report.py`** — Added missing serotype parsers: `get_pneumococcal_serotype()` (SeroBA), `get_acinetobacter_serotype()` (Kaptive), `get_pseudomonas_serotype()` (pasty).
- **`summary_report.py`** — Report column order updated: species ID, MLST, and serotype now precede QC metrics in `sum_report.txt`. Nm/Hi species-specific reports (`nm_sum_report.txt`, `hi_sum_report.txt`) condensed to species-only columns.
- **`params.yaml`** — Added `kraken_db` parameter.

### Improvements
- **`modules/pmga.nf`** — Added `--threads ${task.cpus}` flag; PMGA previously defaulted to 1 thread regardless of the CPU allocation in `nextflow.config`.
- **`nextflow.config`** — Increased BMGAP2 process CPU/memory allocations (`bmgap2_amr`: 4 CPU / 4 GB; `bmgap2_locusextractor`: 4 CPU / 8 GB; `bmgap2_bmscan`: 4 CPU / 4 GB). Added explicit resource block for `pmga` (4 CPU / 8 GB).
- **`sanibel.sh`** — Increased SLURM allocation to 40 CPUs / 200 GB, enabling 4 Unicycler assemblies to run in parallel (down from ~3–4 hrs to ~75 min for a 12-sample run). Added post-run timestamp rename of the output directory.
- **`nextflow.config`** — Default `kraken_db` reverted to `minikraken2_v1_8GB_201904`; the newer `k2_standard_8GB_20260226` database showed lower species-level classification rates due to increased k-mer ambiguity from a larger reference genome set compressed into the same 8 GB space.

### README
- Reorganised **Modules** section: Lyveset moved to Quality Control; PMGA and BMGAP2 moved to Species-Specific; added new **AMR & Mobile Genetic Elements** category for AMRFinderPlus and PlasmidFinder.
- Clarified disk requirement note to specify it applies to the minikraken2 / standard-8 databases.

### Complete DSL2 Rewrite
The pipeline has been fully rewritten in modern Nextflow DSL2.

- Main workflow file renamed from `flaq_amr_plus2.nf` → `sanibel.nf`.
- Input handling moved from manual string enumeration (`Channel.fromList`) to `channel.fromFilePairs`, supporting both Illumina native and simplified file naming in a single workflow.
- All processes now follow the `tuple val(meta), path(...)` pattern with a `meta` map (replaces raw sample name strings), enabling per-sample metadata propagation throughout the pipeline.
- All modules use named outputs (`emit:`) for explicit channel wiring.

### Renamed / Replaced Modules
The legacy `pyTask*` and `plusAnalyses` modules have been replaced:

| 1.3.0 | 2.0.0 |
|-------|-------|
| `pyTask1` | `parse_assembly` |
| `pyTask2` | *(removed — read metrics now sourced via `readssum` + `meta.genome_size`)* |
| `pyTask3` | *(removed — typing data threaded via individual files)* |
| `pyTask4` | *(removed — replaced by `summary_report`)* |
| `plusAnalyses` | `summary_report` + individual species modules (see below) |

### Extracted Species Modules
Species-specific analyses previously bundled as inline bash inside `plusAnalyses.nf` are now independent, containerized Nextflow modules:

- `legsta` — *Legionella pneumophila* typing (Legsta 0.5.1)
- `kleborate` — *Klebsiella* screening (Kleborate 3.2.4)
- `shigatyper` — *Shigella* serotyping (ShigaTyper 2.0.5)
- `emm_typing` — Group A *Streptococcus* emm typing (emm-typing-tool 0.0.1)
- `seqsero2` — *Salmonella* serotyping (SeqSero2 1.3.2)
- `serotypefinder` — *E. coli* serotyping (SerotypeFinder 2.0.2)
- `plasmidfinder` — Plasmid detection (PlasmidFinder 3.0.3)

### New Modules
Four new species-specific typing modules added:

- **`seroba`** — *Streptococcus pneumoniae* serotyping (SeroBA 2.0.5)
- **`pasty`** — *Pseudomonas aeruginosa* serogroup typing (pasty 2.2.1)
- **`kaptive_ab`** — *Acinetobacter baumannii* K/OC locus typing (Kaptive 3.2.0)
- **`kaptive_vp`** — *Vibrio parahaemolyticus* K/O locus typing (Kaptive 3.2.0)

### BMGAP2 Integration
Three new modules added for enhanced *N. meningitidis* and *H. influenzae* analysis:

- **`bmgap2_amr`** — Mutation-based AMR profiling
- **`bmgap2_locusextractor`** — Vaccine antigen identification
- **`bmgap2_bmscan`** — Species confirmation

BMGAP2 runs automatically on every sample; the python scripts check the MLST scheme internally and skip non-Nm/Hi samples. `params.bmgap2_db` defaults to `/blue/bphl-florida/share/bmgap2` (HiPerGator path).

### Container Version Updates
| Module | 1.3.0 | 2.0.0 |
|--------|-------|-------|
| `fastqc` / `fastqc2` | 0.11.9 | 0.12.1 |
| `trimmomatic` | 0.39 | 0.40 |
| `bbtools` | 38.76 | 39.34 |
| `multiqc` | 1.8 | 1.33 |
| `mash` | 2.2 | 2.3 |
| `unicycler` | 0.4.7 | 0.5.1 |
| `kraken` | 2.0.8-beta | 2.17.1 |
| `quast` | 5.0.2 | 5.3.0 |
| `readssum` (lyveset) | 1.1.4f | 2.0.1 |
| `prokka` | 1.14.5 | 1.15.6 |
| `amrfinder` | 3.10.1 | 4.2.7 |
| `mlst` | 2.19.0 | 2.32.2 |
| `pmga` | latest | 3.0.2 |
| `kleborate` | 2.2.0 | 3.2.4 |
| `shigatyper` | 2.0.1 | 2.0.5 |
| `seqsero2` | 1.2.1 | 1.3.2 |
| `serotypefinder` | 2.0.1 | 2.0.2 |
| `plasmidfinder` | 2.1.6 | 3.0.3 |

### Breaking Changes
- **`kleborate`** updated for v3 CLI: new flags (`-a`, `-o kleborate_out`, `-p kpsc`, `--trim_headers`); output path changed to `kleborate_out/klebsiella_pneumo_complex_output.txt`.
- **`plasmidfinder`** updated for v3: entry point changed from `plasmidfinder.py` to `python -m plasmidfinder`.

### Configuration Changes
- Single `nextflow.config` replaces the `configs/config_template.config` split used in 1.3.0.
- Added `profiles` block supporting `standard`, `docker`, `singularity`, and `apptainer` execution profiles.
- CPU and memory resource added for every process.
- `params.bmgap2_db` default added.

### Bug Fixes
- Fixed 19 Nextflow DSL2 linter errors in `sanibel.nf`: moved top-level statements inside `workflow {}`, renamed `Channel` → `channel` (lowercase), and prefixed unused closure parameters with `_`.
- `bbtools_phix`: fixed `-in`/`-in2` flag order causing read-pair swap.
- `fastqc2`: fixed input declared as `path` instead of `tuple val(meta), path`.
- `kraken`: fixed container path and database mount.
- `prokka`: added `export _JAVA_OPTIONS="-XX:-UsePerfData"` to suppress JVM crash on HiPerGator.
- `unicycler`: reduced memory request to avoid SLURM OOM kills.
- `readssum`: now uses `meta.genome_size` directly instead of reading pyoutputs.
- `sanibel.nf`: fixed closure parameter warnings — unused params prefixed with `_`; params shadowing imported process names renamed.

### Architecture — Eliminated pyoutputs Accumulation Pattern
The in-place CSV accumulation pattern (`parse_assembly` → `parse_reads` → `parse_typing` mutating a shared file per sample) has been fully removed and replaced with a clean Nextflow data-flow approach.

#### Meta Enrichment
After `parse_assembly`, the workflow now enriches `meta` inline:
- `meta.mash_genus` — Mash top-hit genus (e.g. `Salmonella`)
- `meta.mash_species` — Mash top-hit genus + species (e.g. `Salmonella_enterica`)
- `meta.genome_size` — total assembly length (used by `readssum` for coverage calculation)

#### Summary Report Rewrite
`bin/summary_report.py` completely rewritten:
- Discovers sample IDs from `*_assembly_stats.txt` files staged in the work directory
- Parses each mandatory staged file directly (`_assembly_stats.txt`, `_readMetrics.txt`, prokka `.txt`, `.mlst`, Kraken `.report`, `sta.txt`)
- Reads species-specific outputs from `--outdir/{sample_id}/tool/` (serotypefinder, kleborate, seqsero2, emm_typing, shigatyper, legsta)
- BMGAP2: checks for `bmgap2_amr/{sample_id}*amr_data.json` — if present, parses all three BMGAP2 output dirs
- Routes by MLST scheme: `sum_report.txt` (standard), `sum_report_nm.txt` (neisseria), `sum_report_hi.txt` (hinfluenzae)

#### Species Gating
All 11 species-specific modules now gate via `meta.mash_genus` / `meta.mash_species` Groovy interpolation in their bash blocks. Inputs no longer include a pyoutputs path.

#### BMGAP2 Updates
- All three BMGAP2 modules now thread `mlst_file` through the chain (was pyoutputs)
- Python scripts now read MLST scheme from the `.mlst` file (whitespace field[1]) instead of a pyoutputs CSV field
- Fixed `assembly_dir` path: `{id}_assembly/` → `assembly/`
- `params.meningitis` flag removed — BMGAP2 self-gates via MLST scheme

### Output Directory Standardization
| Output | Before | After |
|--------|--------|-------|
| Unicycler assembly | `{sample_id}_assembly/` | `assembly/` |
| AMRFinder | *(inline)* | `amrfinder/` |
| MLST | *(inline)* | `mlst/` |
| SeqSero2 | `seqsero2_output/` | `seqsero2/` |
| Kleborate | `kleborate_output/` | `kleborate/` |
| SerotypeFinder | `serotypefinder_output/` | `serotypefinder/` |
| emm-typing | `emm_output/` | `emm_typing/` |

---

## [1.3.0] — 2025-10-16

Initial tagged release.
