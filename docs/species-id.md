# Species Identification

Sanibel identifies a sample by whole-genome average nucleotide identity (ANI). Mash, Kraken2 and
16S BLAST nominate candidate species, Sanibel downloads reference genomes for every
candidate and skani compares the assembly against all of them. The reference skani ranks
first is the identification and it decides which species-specific modules run.
The ANI and aligned-fraction thresholds set the confidence reported in `species_id_qc`.

The three nominating tools are not competing answers to choose between. Their job is to
make sure the correct genome ends up in the pool for skani to test. A 2-of-3 vote across
the same three tools is also written to `candidate_species.txt`, but only as a review
record for the case where skani clears nothing.

## Candidate nomination

Every sample produces three independent identifications from the cleaned reads and the
assembly:

| Source | What it reports |
| ------ | --------------- |
| Mash | Closest RefSeq sketch (genus, species, accession, distance) |
| Kraken2 | Read-level classification (genus, species, % reads) |
| 16S rRNA BLAST | Top 16S hits against the NCBI rRNA 16S DB (genus, % identity) |

A 16S hit only counts toward ID once it clears **400 bp and 98.7% identity**, and 16S reports a
genus, never a species. Hits of at least **1400 bp** rank above any shorter hit, then by identity,
then by bitscore. When hits tied at the top name more than one genus, all of them are reported,
for example `Escherichia/Shigella sp.` The same value fills the `blast16s:` evidence in
`candidate_species.txt`. The full BLAST table is published to
`params.output/<sample_id>/blast_16s/` and is not summarized in `sum_report.txt`.

## Building the candidate pool

The three nominations are merged into a ranked list rather than a single winner:

- Each tool's top 3 is seeded into the pool whether or not the others agree (Mash by distance,
  Kraken2 by reads, 16S by the top-hit ranking). 16S nominates the species named on each
  qualifying hit; skani decides whether it is right.
- Remaining slots fill by number of supporting tools (desc), then Mash distance (asc),
  then 16S %identity (desc).
- The pool is capped at **15** candidates.
- When the capped pool holds *E. coli* or any *Shigella*, the missing members of that complex
  (*E. coli*, *S. sonnei*, *S. flexneri*, *S. boydii*, *S. dysenteriae*) are added past the cap,
  so skani always has a genome for the species ShigaTyper names (see below).
- A name with no species epithet (`Genus sp.`, or a Mash reference with only a genus) never
  enters the pool, because NCBI cannot resolve it to a taxon.

Seeding each tool's top hits regardless of corroboration is deliberate. An uncorroborated
Mash hit is still a genome worth testing and dropping it would keep skani from ever
evaluating the closest reference.

Kraken2 candidates are kept when they clear an adaptive threshold (the larger of 15% of the top
species or 5%) with at least 10 reads, plus one "foreign" top hit for each genus not already
represented. That foreign hit is one way how a possible contaminant reaches the pool.

## Downloading references

Sanibel requests **5 RefSeq genomes per candidate** with NCBI `datasets` and then adds the Mash
sketch representative when one is known, so a candidate yields six genomes if that representative
was not already among the five. Genomes land in a per-sample directory as `species__accession.fna`.
When the taxon lookup fails, the Mash representative and the NCBI reference genome are still tried.
The task fails and is retried twice when no genome downloads for one of the top 3 candidates. On
the last attempt a missing top-3 candidate is logged and skani runs on what did download. The
sample is skipped only when no genome downloads at all: skani does not run, the species reads
`Unknown` and `species_id_qc` reads `No data`. The genomes are not published, only a manifest of
what skani saw.

## Confirming by ANI

skani compares the assembly against every downloaded reference and takes the top hit. References
at or above 50% aligned fraction rank first, then higher ANI, then higher aligned fraction, then
name, so a short high-ANI alignment cannot outrank the real species and ties resolve the same way
on every run. When no reference reaches 50% aligned fraction, the highest ANI wins. That reference
names the species, and the sample is confirmed when the hit clears **95% ANI and 50% aligned
fraction**.

skani runs with its own defaults, which discard a reference below roughly 80% ANI or at aligned
fraction 15 or below before any ANI is reported. The named species is therefore never far below
80% ANI, and no species is named at all only when every reference fell to those two screens. One
consequence: `NO ID (AF < 50%)` can only ever appear for an aligned fraction between 15 and 50.

This is the identification for every genus except *Escherichia* and *Shigella*, which get
one more step below. Everything downstream keys on it. Each species-specific module runs only
for its own organism: SeqSero2 on *Salmonella*, LisSero on *L. monocytogenes* and so on.

## Escherichia and Shigella

*E. coli* and *Shigella* spp. are one genomospecies. References across that complex sit
around 97% ANI of each other, so skani's ranking there reflects which reference reached the
pool rather than which organism the sample is. A sample can top out on *S. sonnei* by three
hundredths of a point over *E. coli* and still be *E. coli*.

So skani's call is provisional for this complex only. A sample enters the extra step when skani
named *E. coli* or any *Shigella*. *E. fergusonii*, *E. albertii* and *E. marmotae* sit near
91-92% ANI and stay out. Both ShigaTyper and SerotypeFinder then run on every selected sample,
and the ShigaTyper prediction fixes the genus:

| Prediction contains | Resolved genus |
| ------------------- | -------------- |
| `Not Shigella or EIEC` | Escherichia |
| `Shigella` | Shigella |
| `EIEC` | Escherichia |
| anything else | no change |

SerotypeFinder does not vote. It detects `wzx`/`wzy`/`fliC` and Shigella carry O antigens
shared with *E. coli*, so it returns an O:H call either way. Its result fills the
`serotype` column on the *Escherichia* branch; ShigaTyper's prediction fills it on the
*Shigella* branch.

With the genus fixed, the skani results are re-read under the same 95 ANI / 50 aligned fraction
gate. When ShigaTyper names a species, the highest-ANI row of that species wins; when it names
only the genus, the highest-ANI row in that genus wins. If no such row passes, the sample stays
unresolved: it keeps skani's top hit and `species_id_qc` reads
`REVIEW (E. coli/Shigella unresolved)`. `skani_species`, `skani_ani`, `skani_align_fraction` and
`skani_reference` are all re-pointed at the resolved row, so all four describe one reference, and
the contamination check follows the resolved genus.

## When skani cannot confirm

A sample that fails the 95 / 50 test still carries skani's top hit as its species, so MLST,
serotyping and PMGA run and the report shows whatever they found. The failure is expressed in
`species_id_qc`:

| `species_id_qc` | When |
|------|------|
| `CONFIRMED` | ANI 95 or better, aligned fraction 50 or better |
| `REVIEW (borderline ANI)` | ANI from 94 up to 95 |
| `REVIEW (E. coli/Shigella unresolved)` | the complex could not be resolved, see above |
| `REVIEW (mixed sample)` | ANI and aligned fraction passed, but `contamination_flag` found a foreign genus; the species call, typing and AMR columns can describe the minor organism |
| `INCONCLUSIVE (ANI < 94%)` | a reference was named but sits below the review band |
| `NO ID (AF < 50%)` | aligned fraction under 50, checked before ANI |
| `NO ID (ANI < 80%)` | no reference reached skani's screen, so none was named |
| `No data` | skani did not run |

The value is `CONFIRMED`, not `PASS`, so the column cannot be mistaken for `assembly_qc`. A reader
seeing a serotype or an ST on an `INCONCLUSIVE` or `NO ID` row has the warning two cells to the left.

For an `INCONCLUSIVE` or `NO ID` row, read
`<sample>/candidate_species/<sample>_candidate_species.txt`. It carries the 2-of-3 vote with a
confidence level and the per-tool evidence, which is the best available call when ANI did not
settle one. See [the vote](#the-2-of-3-vote) below.

Two things are still withheld from an unconfirmed sample, because both can turn a soft
uncertainty into a hard assertion:

- `contamination_flag` reads `Species not confirmed`. The flag compares 16S genera against the
  skani genus and a wrong genus would report `Possible contamination`, which fails `assembly_qc`.
- AMRFinderPlus runs without an organism. The organism drives the point-mutation screen against
  that organism's reference alleles, so a wrong organism invents entries in
  `amr_point_mutations`. The column reads `No data`, meaning mutations were not screened.

### The 2-of-3 vote

The vote runs for every sample and is published whether or not skani confirmed. It collapses the
three nominations into one row:

```text
genus  species  confidence  evidence
```

- Genus is the majority genus across the three tools, with 16S voting its first-ranked
  genus. Species is the majority species among Mash and Kraken2 when they agreed on that genus.
- Confidence is `high` when all three agree, `medium` when two agree, `low` otherwise. Mash and
  Kraken2 agree by matching genus and species; 16S agrees when the winning genus is among its top
  genera. A `low` result is reported as `Inconclusive`.
- `evidence` shows what each tool called, so a disagreement is visible directly.

The row does not feed the summary report and drives no downstream module, so an `INCONCLUSIVE`
or `NO ID` sample is reported on skani's top hit regardless of what the vote says.

## Contamination flag

Contamination is reported once, in `sum_report.txt`. The best 16S hit per contig is kept, each
clearing **99% identity over 1400 bp**, and the sample is flagged when any of those contigs
carries a genus other than the skani-confirmed genus. Genus pairs registered as synonyms are
suppressed, including genera NCBI's 16S database still labels with a pre-reclassification name
(for example *Bacillus* and *Cytobacillus*, *Clostridium* and *Clostridioides*).

| `contamination_flag` | Meaning |
| -------------------- | ------- |
| `None` | no contig carries a full-length 16S of a foreign genus |
| `Possible contamination: <genus> detected on contig <id>` | a full-length 16S of a foreign genus; fails `assembly_qc` |
| `Species not confirmed` | `species_id_qc` is neither `CONFIRMED` nor `REVIEW`, so there is no genus to compare against |
| `No data` | the 16S BLAST output is missing |

### What the flag does not catch

`None` means no full-length foreign 16S was found in the assembly. It does not mean the sample is
pure. The check reads assembled contigs, so it only sees a second organism that assembled a
full-length 16S of its own. A minor contaminant at low coverage usually does not. Ribosomal RNA
operons are repeated and nearly identical, so they collapse or fragment first when coverage is
thin, and the contaminant can contribute contigs, and even AMR genes, while its 16S never appears
at full length.

That failure is quiet. The sample can read `None` and `PASS`, with the only hints sitting in
other columns: a `kraken2_percent` far below what the organism normally scores, an assembly longer
than the species warrants, or resistance genes that belong to a different genus. Read
`contamination_flag` as "no full-length foreign 16S in the assembly", not as "one organism".

## Data flow

```mermaid
flowchart TD
    R[Clean reads] --> M[Mash]
    R --> K[Kraken2]
    A[Assembly] --> B[16S BLAST]

    M --> CP[Candidate pool<br/>ranked, cap 15]
    K --> CP
    B --> CP
    CP --> RR[Reference download<br/>up to 5 RefSeq genomes each]
    RR --> SK[skani ANI<br/>95 / 50 confirms the species]
    SK -->|E. coli / Shigella| EC[ShigaTyper + SerotypeFinder<br/>resolve the complex]
    EC --> TY
    SK -->|top hit| TY[Species and genus]
    TY --> SP[Species-Specific Modules]
    SK -->|no reference at all| UN[Species = Unknown<br/>typing skipped]

    M --> AG[2-of-3 vote]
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
