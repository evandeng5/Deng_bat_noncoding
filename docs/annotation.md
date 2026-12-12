# BAR annotation and GO enrichment

Both targets use the discovery module's GRCh38 BED output. To start with archived results, set `annotation.bars` to the ancestral foreground and `annotation.cnes` to the complete tested background in a local config. Genome-wide intersections and enrichment use the original acceleration-tested intervals. The Figure 3 displays extend two of them.

| Locus | Tested interval (hg38, 1-based inclusive) | Figure 3 display | FIMO scan | Human reporter insert length |
|---|---|---|---|---:|
| RYR2-P, BAR051.chr1 | chr1:237042033–237042152 (120 bp) | chr1:237042033–237042169 (137 bp) | chr1:237041929–237042278 (350 bp) | 349 bp |
| CAMK2D-E, BAR192.chr4 | chr4:113760326–113760389 (64 bp) | chr4:113760236–113760389 (154 bp) | chr4:113760171–113760366 (196 bp) | 212 bp |

## Gaps in the displayed alignments

The `gaps` target reuses the aligned FASTAs or MAF extraction configured for the motif windows. It counts human bases opposite a gap in every sampled bat within chr1:237042105–237042169 or chr4:113760236–113760293 (one-based, inclusive). The output TSVs in `results/gaps/{locus}/` list MSA columns, reference positions, outgroup support and totals. The archived alignments yield 19 positions for RYR2-P and 24 for CAMK2D-E. Requiring a called base in all six outgroups gives 15 and 9. These counts refer to alignment columns. Polarizing individual indels on the ancestral branch would require additional inference.

## Human cCREs

Download the six-column GRCh38 registry from the **v3** release. The workflow verifies the SHA-256 of the uncompressed BED. [Version history](https://screen.encodeproject.org/index/cversions) · [Exact SCREEN v3 BED](https://downloads.wenglab.org/V3/GRCh38-cCREs.bed)

```bash
mkdir -p data/annotation
curl --fail --location https://downloads.wenglab.org/V3/GRCh38-cCREs.bed -o data/annotation/GRCh38-cCREs.bed
snakemake --cores 1 ccre
```

`results/annotation/screen.tsv` records every element with ≥1 overlapping base, its EH38E accession, class and overlap length. A BAR without a match gets a dot and overlap length zero. `screen_counts.tsv` counts each BAR once. Study aliases chr23 and chr24 are normalized to chrX and chrY before intersection.

With the final 546 intervals and the official 1,063,878-row v3 registry, **160 BARs (29.3%)** overlap at least one cCRE. An independent `bedtools intersect -u` gave the same count. The archived Table S4 generator joined chr23 directly to the UCSC names in the registry and reported 158. The two recovered X-chromosome records are shown below. The tested RYR2-P and CAMK2D-E still overlap EH38E2876262 (PLS, 120 bp) and EH38E2321507 (pELS, 41 bp), respectively.

| Current Table S4 ID | GRCh38 (1-based inclusive) | Recovered SCREEN v3 overlaps |
|---|---|---|
| BAR528.chrX | chrX:47573000–47573129 | EH38E3933433 (dELS, CTCF-bound; 75 bp) and EH38E3933434 (dELS; 50 bp) |
| BAR532.chrX | chrX:72068401–72068449 | EH38E2758351 (pELS, CTCF-bound; 9 bp) |

Run `snakemake --use-conda --cores 4 bar_annotations` to join the GREAT and SCREEN results by exact tested coordinates. `results/annotation/ancestral_bars.tsv` assigns BAR001 through BAR546 in chromosome order on the study data. It includes the representative gene, the full set of assignments, signed TSS distances and matched cCRE accessions and classes. Chromosome coordinates in this table are one-based inclusive.

Across all 546 rows, the representative genes and signed distances matched the archived Table S4 builder's output. Twelve intervals had no GREAT gene assignment.

## GO biological processes

```bash
snakemake --cores 4 --use-conda enrichment
```

The rule checks that every foreground interval occurs in the complete tested background. It converts both BED starts to one-based coordinates with `start0 + 1` when constructing GRanges. rGREAT 2.12.2 uses the hg38 GREAT TSS set and basalPlusExt regulatory domains (5 kb upstream, 1 kb downstream, up to 1 Mb extension). It uses the tested CNEs as the genomic background, excludes assembly gaps and obtains GO biological processes from org.Hs.eg.db. The minimum gene set size and minimum number of region hits are both five. A term passes when both BH-adjusted P values are <0.05 and its region fold enrichment is >2. Resnik similarity and binary_cut at 0.8 cluster the passing terms. The lowest binomial adjusted P identifies each cluster's representative. [rGREAT region test](https://jokergoo.github.io/rGREAT/reference/great.html) · [Adjustment after minimum-hit filtering](https://jokergoo.github.io/rGREAT/reference/getEnrichmentTable-GreatObject-method.html)

`results/enrichment/` contains all tested terms, enriched terms and cluster IDs, cluster representatives, region–gene associations with signed TSS distances, and R session information. `bar_genes.tsv` retains all GREAT assignments. The study's Table S4 selected the assigned gene with the smallest absolute distance for its single-gene display.

For the corrected study rerun, rGREAT 2.12.2, simplifyEnrichment 2.4.1 and org.Hs.eg.db 3.22.0 under R 4.5.3 yielded 2,080 tested terms, 13 significant terms and four representatives. All 13 Table S3 GO IDs and all four Figure 1B representatives were retained. The binomial adjusted P for GO:0010881 changed from 5.9903 × 10⁻⁸ to 5.9262 × 10⁻⁸. The associated gene count remained five. [Recomputed values for all 13 terms](validation/great_enriched.tsv)
