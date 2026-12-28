<p align="center">
  <img src="assets/sanibel_pipeline_logo_v2.svg" alt="Sanibel logo" width="600"/>
</p>

<p align="center">
  <em>⚠️ For research use only. Results were obtained by procedures that were not CLIA validated.</em>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Pipeline-Sanibel%202.1-blue?style=plastic" />
  <img src="https://img.shields.io/badge/Nextflow-≥23.04-brightgreen?style=plastic&logo=nextflow" />
  <img src="https://img.shields.io/badge/Python-3.10+-yellow?style=plastic&logo=python" />
  <img src="https://img.shields.io/badge/License-Apache%202.0-red?style=plastic" />
</p>

## 🦠🧬 Overview

Sanibel is Florida BPHL's Nextflow bacterial whole-genome sequencing (WGS) analysis pipeline. It performs quality control, *de novo* assembly, taxonomic classification, species identification, sequence typing and antimicrobial resistance (AMR) detection on paired-end Illumina short reads.

Species identification uses a candidate-pool design: Mash, Kraken2 and 16S rRNA BLAST nominate a ranked pool of candidate species, multiple RefSeq genomes are downloaded per candidate and skani confirms the species by whole-genome ANI. skani is the arbiter for the reported organism and the contamination flag. A confident call requires ANI ≥ 95% and alignment fraction ≥ 50% for a positive ID. *E. coli* and *Shigella* are the one exception: ANI cannot separate them, so ShigaTyper picks the genus and skani then names the species within it.

Species-specific typing modules run automatically based on species identification results: *Legionella pneumophila* (Legsta), *Klebsiella* (Kleborate), *E. coli*/*Shigella* (SerotypeFinder and ShigaTyper, both), *Streptococcus pyogenes/dysgalactiae* (EMM typing), *Salmonella* (SeqSero2), *Streptococcus pneumoniae* (SeroBA), *Pseudomonas aeruginosa* (pasty), *Acinetobacter baumannii* (Kaptive), *Vibrio parahaemolyticus* (Kaptive), *Listeria monocytogenes* (LisSero) and *Neisseria meningitidis*/*Haemophilus influenzae* (PMGA). PlasmidFinder runs on all samples.

### ⚙️ Dependencies

- **Nextflow** 23.04–26.x - [installation guide](https://github.com/nextflow-io/nextflow)
- **Apptainer/Singularity** - [installation guide](https://apptainer.org/docs/user/latest/)
- **Python** 3.10+ - [installation guide](https://docs.python.org/3/using/index.html)
- **SLURM** workload manager (required for HiPerGator; otherwise not required)

All bioinformatics tools run inside containers. The scripts in `bin/` run with python3.

### 💻 Resource Requirements

Sanibel can run on any system with Nextflow and Apptainer installed, but is **strongly recommended to run on an HPC environment**. The most resource intensive step is **Unicycler** (*de novo* assembly via SPAdes), which runs once per sample.

- **CPUs:** 20 recommended (runs 2 assemblies in parallel); minimum 4
- **RAM:** 64 GB recommended; minimum 16 GB
- **Disk:** ~10 GB per sample (input + output); ~8.5 GB for the Kraken2 database (if using minikraken or standard-8 Kraken2 databases)

> **Running locally with fewer CPUs:** Nextflow will still run but your machine will be oversubscribed during assembly. Each Unicycler job requests 10 CPUs by default, on a machine with fewer cores the OS will time-share threads and assembly will complete more slowly but will not fail. You can lower the `cpus` value for `unicycler` in `nextflow.config` to match your hardware.

**Estimated runtime** (12 samples, 20 CPUs, HPC): ~2 hours total.

### 🛠️ Setup

#### 1. Clone this repository and enter the repository directory

```bash
$ git clone https://github.com/BPHL-Molecular/Sanibel
$ cd Sanibel/
```

#### 2. Python

HiPerGator users can skip this step: `sanibel.sh` loads Python with `module load python3`. Everyone else needs `python3` on the PATH when Nextflow runs, for example from a conda environment:

```bash
$ conda create -n sanibel -c conda-forge python=3.10
$ conda activate sanibel
```

#### 3. Configure params.yaml

Edit `params.yaml` and set paths for your environment:

```yaml
# Input / Output absolute path, no trailing slash "/"
input:  "/full/path/to/fastqs"
output: "/full/path/to/output"

# non-Florida-BPHL users: uncomment and set your Kraken2 database directory
#kraken_db:  "/full/path/to/kraken2/database"
```

> **Florida BPHL users:** only `input` and `output` need to be set.

> **Non-Florida BPHL users:** uncomment `kraken_db` by removing the leading `#` and set its path.

#### 4. Configure sanibel.sh

> At Florida BPHL we use **Apptainer** on HiPerGator for containerization. `sanibel.sh` is pre-configured for SLURM + Apptainer and is the recommended submission method for HiPerGator users.

Add your email address for job notifications and set `NXF_APPTAINER_CACHEDIR` to your image cache directory:

```bash
#SBATCH --mail-user=your@email.gov
export NXF_APPTAINER_CACHEDIR=/path/to/apptainer/cache
```

#### 5. Kraken2 Setup for Non-Florida-BPHL Users

> **Florida BPHL users:** The `kraken_db` path in `params.yaml` is pre-set. Skip this section entirely.

For non-Florida BPHL users, a Kraken2 database must be downloaded before running the pipeline. These are available [here](https://benlangmead.github.io/aws-indexes/k2). Once downloaded, set the location path in the `params.yaml` file. We suggest using the Standard-8 for balanced sensititivy/accuracy and speed.

### How to Run

Place input FASTQ files in the directory specified by `params.input`. Both Illumina native (`SAMPLE_S1_L001_R1_001.fastq.gz`) and simplified (`SAMPLE_1.fastq.gz`) naming conventions are supported. Each sample needs exactly one pair of files: merge multi-lane runs first, because two pairs that resolve to the same sample ID stop the run with an error.

### 🐊 HiPerGator Usage
```bash
sbatch sanibel.sh
```

### ⚡ Local Usage
```bash
nextflow run sanibel.nf -profile apptainer -params-file params.yaml
```

### Workflow Diagram

```mermaid
flowchart LR
    IN[Paired FASTQ] --> QC["Quality control<br/>FastQC · Trimmomatic · BBTools"]
    QC --> ASM["Assembly<br/>Unicycler · Quast"]
    ASM --> SID["Species ID<br/>Mash · Kraken2 · 16S rRNA BLAST<br/>confirmed by skani ANI"]
    SID --> TYP["Annotation and Typing<br/>Prokka · MLST · Serotyping"]

    ASM --> AMR["AMR and plasmids<br/>AMRFinder · PlasmidFinder"]
    QC --> AMR

    QC --> REP[summary_report]
    ASM --> REP
    SID --> REP
    TYP --> REP
    AMR --> REP

    REP --> OUT["sum_report.txt<br/>amr_report.txt"]
    REP --> MQ["multiqc_global<br/>sanibel_report.html"]

    style SID fill:#9f9,stroke:#333,color:#000
    style REP fill:#f96,stroke:#333,stroke-width:2px,color:#000
    style OUT fill:#f96,stroke:#333,color:#000
    style MQ fill:#f96,stroke:#333,color:#000
```

For how the species ID vote, candidate pool and skani ANI confirmation fit together, see [docs/species-id.md](docs/species-id.md).

### 🧩 Modules

Sanibel is made possible thanks to the following tools:

<small>

**Quality Control** - [FastQC](https://github.com/s-andrews/FastQC) · [Trimmomatic](https://github.com/usadellab/Trimmomatic) · [BBTools](https://github.com/bbushnell/BBTools) · [MultiQC](https://github.com/MultiQC/MultiQC) · [SeqKit](https://github.com/shenwei356/seqkit)

**Assembly & Annotation** - [Unicycler](https://github.com/rrwick/Unicycler) · [QUAST](https://github.com/ablab/quast) · [Prokka](https://github.com/tseemann/prokka)

**Typing & Classification** - [Mash](https://github.com/marbl/Mash) · [Kraken2](https://github.com/DerrickWood/kraken2) · [BLAST](https://blast.ncbi.nlm.nih.gov) · [NCBI Datasets](https://github.com/ncbi/datasets) · [skani](https://github.com/bluenote-1577/skani) · [MLST](https://github.com/tseemann/mlst)

**Species-Specific Serotyping** - [Legsta](https://github.com/MDU-PHL/legsta) · [Kleborate](https://github.com/klebgenomics/Kleborate) · [ShigaTyper](https://github.com/CFSAN-Biostatistics/shigatyper) · [emm-typing-tool](https://github.com/ukhsa-collaboration/emm-typing-tool) · [SeqSero2](https://github.com/denglab/SeqSero2) · [SerotypeFinder](https://bitbucket.org/genomicepidemiology/serotypefinder) · [PMGA](https://github.com/CDCgov/PMGA) · [SeroBA](https://github.com/sanger-pathogens/seroba) · [pasty](https://github.com/rpetit3/pasty) · [Kaptive](https://github.com/klebgenomics/Kaptive) · [LisSero](https://github.com/MDU-PHL/LisSero)

**AMR & Mobile Genetic Elements** - [AMRFinderPlus](https://github.com/ncbi/amr) · [PlasmidFinder](https://bitbucket.org/genomicepidemiology/plasmidfinder)

</small>

### 📁 Output

All results are written to `params.output/<sample_id>/`. Two summary files are written to `params.output/`:

| File | Samples | Cols | Key fields |
|------|---------|------|------------|
| `sum_report.txt` | All | 27 | ID · species-ID QC · contamination flag · assembly QC · skani species/ANI/reference · Mash · Kraken2 · serotype · MLST scheme/ST · QC metrics (reads, coverage, assembly stats, GC, CDS) |
| `amr_report.txt` | All | 5 | ID · carbapenemase target genes · AMR genes · point mutations · AMR subclasses |

Report values use a fixed vocabulary. A value is never blank, and only one of these means the answer is negative:

| Value | Meaning |
|------|---------|
| `No data` | the tool did not run, or its output was missing or unreadable, is not a negative result |
| `Not detected` | the tool ran and the locus is absent from the assembly |

For *N. meningitidis*, `serotype` ends with the MLST clonal complex in parentheses, such as `W (CC11)`. The complex comes from the `clonal_complex` column of the `neisseria` PubMLST profile table and is appended whenever the ST has one, so a sample with no serogroup reads `Not detected (CC11)`.

A sample whose ID does not clear the ANI thresholds is still typed on skani's top hit, so MLST and serotyping results appear alongside a `species_id_qc` of `REVIEW`, `INCONCLUSIVE` or `NO ID`. Two results are withheld: `contamination_flag`, and the AMRFinderPlus `-O` organism, which leaves `amr_point_mutations` reading `No data`.

`contamination_flag` reads `Species not confirmed` when `species_id_qc` is `INCONCLUSIVE`, `NO ID` or `No data`, because there is no genus to compare against. See [docs/species-id.md](docs/species-id.md#contamination-flag).

`params.output/pipeline_info/` holds the Nextflow run record: `trace.txt`, `execution_report.html` and `timeline.html`.

The NCBI 16S rRNA BLAST database is downloaded once into `params.blast16s_db_dir` (default `db/16s_blastdb` under the launch directory) and reused by every later run. Its download date appears in the Software Versions table of `sanibel_report.html`. To refresh it, delete that directory before the next run.

### 🤝 Contributing
We welcome contributions to make Sanibel better! Feel free to open issues or submit pull requests to suggest any additional features or enhancements!

### 📧 Contact
**Email**: bphl-sebioinformatics@flhealth.gov

### ⚖️ License
Sanibel is licensed under the [Apache License](https://github.com/BPHL-Molecular/Sanibel/blob/main/LICENSE).
