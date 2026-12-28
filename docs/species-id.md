| `Species not confirmed` | `species_id_qc` is neither `CONFIRMED` nor `REVIEW`, so there is no genus to compare against |# Species identification

Sanibel identifies a sample by whole-genome average nucleotide identity (ANI). Mash, Kraken2 and
16S BLAST nominate candidate species, Sanibel downloads reference genomes for every
candidate and skani compares the assembly against all of them. The reference skani ranks
first is the identification and it decides which species-specific modules run.
The ANI and aligned-fraction thresholds set the confidence reported in `species_id_qc`; they
do not decide whether typing runs.

The three nominating tools are not competing answers to choose between. Their job is to
make sure the correct genome ends up in the pool for skani to test. A 2-of-3 vote across
the same three tools is also written to `candidate_species.txt`, but only as a review
record for the case where skani clears nothing.

Code referenced here lives in [`sanibel.nf`](../sanibel.nf), the `candidate*` / `*species*`
/ `skani` modules and two scripts in [`bin/`](../bin). Every threshold links to the
constant that defines it, so a change in the code surfaces the doc in the same review.

## Candidate nomination

Every sample produces three independent identifications from the cleaned reads and the
assembly:

| Source | Module | What it reports |
| ------ | ------ | --------------- |
| Mash | `mash` then `parse_assembly` | Closest RefSeq sketch (genus, species, accession, distance) |
| Kraken2 | `kraken` | Read-level classification (genus, species, % reads) |
| 16S rRNA BLAST | `blast_16s` | Top 16S hits against the NCBI rRNA 16S DB (genus, %identity) |

A 16S hit only counts toward ID once it clears
[**400 bp and 98.7% identity**](../bin/sanibel_taxonomy.py#L16-L17), and 16S reports a genus,
never a species. [`blast16s_top_hit`](../bin/sanibel_taxonomy.py#L203-L218) ranks hits of at
least [**1400 bp**](../bin/sanibel_taxonomy.py#L19) above any shorter hit, then by identity,
then bitscore. When hits tied at the top name more than one genus, all of them are reported,
for example `Escherichia/Shigella sp.` The same value fills the `blast16s:` evidence in
`candidate_species.txt`. The full BLAST table is published to
`params.output/<sample_id>/blast_16s/` and is not summarized in `sum_report.txt`.

## Building the candidate pool

`build_candidates` ([module](../modules/build_candidates.nf),
[script](../bin/build_candidate_pool.py)) merges the three nominations into a ranked list
rather than a single winner:

- Each tool's [top 3](../bin/build_candidate_pool.py#L31) is seeded into the pool whether
  or not the others agree (Mash by distance, Kraken2 by reads, 16S by the top-hit ranking).
  16S nominates the species named on each qualifying hit; skani decides whether it is right.
- Remaining slots fill by number of supporting tools (desc), then Mash distance (asc),
  then 16S %identity (desc).
- The pool is capped at [**15**](../bin/build_candidate_pool.py#L32) candidates.
- When the capped pool holds *E. coli* or any *Shigella*, the missing members of that complex
  (*E. coli*, *S. sonnei*, *S. flexneri*, *S. boydii*, *S. dysenteriae*) are added past the cap
  with the tool label `ec_shigella`, so skani always has a genome for the species ShigaTyper
  names (see below).
- A name with no species epithet (`Genus sp.`, or a Mash reference with only a genus) never
  enters the pool, because NCBI cannot resolve it to a taxon.

Seeding each tool's top hits regardless of corroboration is deliberate. An uncorroborated
Mash hit is still a genome worth testing and dropping it would keep skani from ever
evaluating the closest reference.

[Kraken2 candidates](../bin/build_candidate_pool.py#L27-L29) are kept when they clear an
adaptive threshold (the larger of 15% of the top species or 5%) with at least 10 reads,
plus one "foreign" top hit for each genus not already represented. That foreign hit is one way how
a possible contaminant reaches the pool.

## Downloading references

`candidate_references` ([module](../modules/candidate_references.nf)) requests
[**5 RefSeq genomes per candidate**](../modules/candidate_references.nf#L14) with NCBI
`datasets` and then adds the Mash sketch representative when one is known, so a candidate
yields six genomes if that representative was not already among the five. Genomes land
in a per-sample directory as `species__accession.fna`. When the taxon lookup fails, the Mash
representative and the NCBI reference genome are still tried. The task fails, and is retried
twice, when no genome downloads for one of the top 3 candidates or for any candidate at all.
After the last retry the sample is skipped: skani does not run, `meta.species` is `Unknown`
and `species_id_qc` reads `No data`. The genomes are not published, only a manifest of what
skani saw.

## Confirming by ANI

`skani` ([module](../modules/skani.nf)) runs `skani dist` of the assembly against every
downloaded reference, sorts by ANI and takes the top hit. The species half of that reference's
filename becomes `{id}_skani_species.txt`. A second file, `{id}_skani_confirmed.txt`, reads
`yes` when the hit clears [**95% ANI and 50% aligned fraction**](../modules/skani.nf#L15-L16)
and `no` when it does not. `skani dist` runs with its defaults, which drop a pair below
approximately 80% ANI (`-s 80`, a k-mer sketch estimate rather than the final ANI) or at aligned
fraction 15 or below (`--min-af 15`). The named species is therefore never far below 80% ANI, and
the species file is empty only when no reference survived those two filters. One consequence:
`NO ID (AF < 50%)` can only ever appear for an aligned fraction between 15 and 50.

This is the identification for every genus except *Escherichia* and *Shigella*, which get
one more step below. Everything downstream keys on it.

Back in [`sanibel.nf`](../sanibel.nf#L191-L199), both files are joined onto each sample's
metadata (`ch_meta_prov`), defaulting to `Unknown` when skani returned nothing:

```groovy
ch_meta_prov = ch_meta_by_id
    .join(ch_skani.species.map   { meta, f -> [ meta.id, f.text.trim() ] }, remainder: true)
    .join(ch_skani.confirmed.map { meta, f -> [ meta.id, f.text.trim() ] }, remainder: true)
    .map { id, meta, sp, conf -> [ id, meta + [ species: sp ?: 'Unknown', genus: ..., species_confirmed: ... ] ] }
```

Every species-specific module filters on `meta.species` or `meta.genus` from that call:
`seqsero2` on *Salmonella*, `lissero` on *L. monocytogenes* and the rest.

## Escherichia and Shigella

*E. coli* and *Shigella* spp. are one genomospecies. References across that complex sit
around 97% ANI of each other, so skani's ranking there reflects which reference reached the
pool rather than which organism the sample is. A sample can top out on *S. sonnei* by three
hundredths of a point over *E. coli* and still be *E. coli*.

So skani's call is provisional for this complex only. `inComplex` in
[`sanibel.nf`](../sanibel.nf#L54-L56) selects it, `species == Escherichia_coli` or
`genus == Shigella`. *E. fergusonii*, *E. albertii* and *E. marmotae* sit near 91-92% ANI
and stay out. Both `shigatyper` and `serotypefinder` then run on every selected sample,
and [`resolve_ec_shigella`](../modules/resolve_ec_shigella.nf) reads the ShigaTyper
prediction:

| Prediction contains | Resolved genus |
| ------------------- | -------------- |
| `Not Shigella or EIEC` | Escherichia |
| `Shigella` | Shigella |
| `EIEC` | Escherichia |
| anything else | no change |

SerotypeFinder does not vote. It detects `wzx`/`wzy`/`fliC`, and Shigella carry O antigens
shared with *E. coli*, so it returns an O:H call either way. Its result fills the
`serotype` column on the *Escherichia* branch; ShigaTyper's prediction fills it on the
*Shigella* branch.

With the genus fixed, [`resolve_ec_shigella.py`](../bin/resolve_ec_shigella.py) re-reads
the skani TSV under the same 95 ANI / 50 aligned fraction gate. When ShigaTyper names a
species, it takes the highest-ANI row of that species; when it names only the genus, the
highest-ANI row in that genus. If no such row passes, the sample stays unresolved: it keeps
skani's top hit and `species_id_qc` reads `REVIEW (E. coli/Shigella unresolved)`. The
resolved species name is what reaches `meta.species`, and
[`skani_fields`](../bin/summary_report.py) re-points `skani_species`, `skani_ani`,
`skani_align_fraction` and `skani_reference` at the same row, so all four describe one
reference. The contamination anchor follows the resolved genus.

## When skani cannot confirm

A sample that fails the 95 / 50 test still carries skani's top hit as `meta.species`, so MLST,
serotyping and PMGA run and the report shows whatever they found. The failure is expressed in
`species_id_qc` and nowhere else. [`compute_id_qc`](../bin/summary_report.py#L199-L213) labels it:

| `species_id_qc` | When |
|------|------|
| `CONFIRMED` | ANI 95 or better, aligned fraction 50 or better |
| `REVIEW (borderline ANI)` | ANI from 94 up to 95 |
| `REVIEW (E. coli/Shigella unresolved)` | the complex could not be resolved, see above |
| `INCONCLUSIVE (ANI < 94%)` | a reference was named but sits below the review band |
| `NO ID (AF < 50%)` | aligned fraction under 50, checked before ANI |
| `NO ID (ANI < 80%)` | no reference reached skani's screen, so none was named |
| `No data` | skani did not run |

The value is `CONFIRMED`, not `PASS`, so the column cannot be mistaken for `assembly_qc`. A reader
seeing a serotype or an ST on an `INCONCLUSIVE` or `NO ID` row has the warning two cells to the left.

Two things are still withheld from an unconfirmed sample, because both can turn a soft
uncertainty into a hard assertion:

- `contamination_flag` reads `Species not confirmed`. The flag compares 16S genera against
  `skani_genus`, and a wrong genus would report `Possible contamination`, which fails
  `assembly_qc`.
- AMRFinderPlus runs without `-O`. The organism drives the point-mutation screen against that
  organism's reference alleles, so a wrong organism invents entries in `amr_point_mutations`.
  `assets/amrfinder_organisms.tsv` is consulted only when `meta.species_confirmed` is true, and
  the column reads `No data`, meaning mutations were not screened.

For these samples the 2-of-3 vote is the record to review. `aggregate_species_id`
([module](../modules/aggregate_species_id.nf),
[script](../bin/aggregate_species_id.py)) always runs and always publishes it; it does not
matter when skani succeeded. It collapses the three nominations into one row:

```text
genus  species  confidence  evidence
```

- Genus is the majority genus across the three tools, with 16S voting its first-ranked
  genus. Species is the majority species among Mash and Kraken2 when they agreed on that genus.
- [Confidence](../bin/aggregate_species_id.py#L73-L83) is `high` when all three agree,
  `medium` when two agree, `low` otherwise. Mash and Kraken2 agree by matching genus and
  species; 16S agrees when the winning genus is among its top genera. A `low` result is
  reported as `Inconclusive`.
- `evidence` shows what each tool called, so a disagreement is visible directly.

This row is published per sample as `<id>_candidate_species.txt`. It does not feed the
summary report and drives no downstream module.

## Contamination flag

Contamination is reported once, in `sum_report.txt` and is computed by
[`summary_report`](../bin/summary_report.py), not by the vote.
[`detect_contamination`](../bin/sanibel_taxonomy.py#L190-L194) keeps the best 16S hit per
contig, each clearing [**99% identity over 1400 bp**](../bin/sanibel_taxonomy.py#L12-L13), and
flags the sample when any of those contigs carries a genus other than the skani-confirmed
genus. Genus pairs registered as synonyms are suppressed.

| `contamination_flag` | Meaning |
| -------------------- | ------- |
| `None` | no contig carries a full-length 16S of a foreign genus |
| `Possible contamination: <genus> detected on contig <id>` | a full-length 16S of a foreign genus; fails `assembly_qc` |
| `Species not confirmed` | `species_id_qc` is neither `CONFIRMED` nor `REVIEW`, so there is no genus to compare against |
| `No data` | the 16S BLAST output is missing |

## Data flow

```mermaid
flowchart TD
    R[Clean reads] --> M[Mash]
    R --> K[Kraken2]
    A[Assembly] --> B[16S BLAST]

    M --> CP[build_candidates<br/>ranked pool, cap 15]
    K --> CP
    B --> CP
    CP --> RR[candidate_references<br/>up to 5 RefSeq genomes each]
    RR --> SK[skani ANI<br/>95 / 50 sets species_confirmed]
    SK -->|E. coli / Shigella| EC[shigatyper + serotypefinder<br/>resolve_ec_shigella]
    EC --> TY
    SK -->|top hit| TY[species/genus in meta]
    TY --> SP[Species-Specific Modules]
    SK -->|no reference at all| UN[species = Unknown<br/>typing skipped]

    M --> AG[aggregate_species_id<br/>2-of-3 vote]
    K --> AG
    B --> AG
    AG --> REC[candidate_species.txt<br/>review record]
    UN -. review .-> REC

    style SK fill:#9f9,stroke:#333,stroke-width:2px,color:#000
    style EC fill:#cdf,stroke:#333,color:#000
    style UN fill:#fda,stroke:#333,color:#000
    style AG fill:#ddd,stroke:#333,color:#000
    style REC fill:#ddd,stroke:#333,color:#000
```
