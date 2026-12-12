# Conserved noncoding elements and branch-specific acceleration

The discovery target takes reference-ordered, uncompressed, single-copy 21-species MAFs (one per human chromosome), fitted six- and 21-species REV neutral models and the historical human RefSeq GFF3. Edit `config/discovery.yaml` to locate these files. The outputs use 0-based half-open GRCh38 coordinates throughout. The default target covers the ancestral bat branch INT_01.

```bash
snakemake --cores 8 --use-conda discovery
```

The source alignment described in the manuscript used Progressive Cactus 2.8.3 and the Figure 1A guide topology. The human HAL-to-MAF projection used `--dupeMode single --chunkSize 1000000 --noAncestors --filterGapCausingDupes`. The neutral fits used human CDS annotations and `msa_view --4d`, aggregated across chromosomes, and `phyloFit` with the REV model. These alignment and model preparation stages are external inputs. The checksum in the configuration identifies the final named 21-species model used for Table S2. The example shell scripts in `0.genome_analysis/` refer to an earlier tree and branch label.

To prepare MAF inputs from assemblies, provide the Cactus seqFile with the study guide tree and the Table S1 assemblies. Use the following command pattern for each reference accession in the configuration. The HAL and MAF job stores must have distinct paths. [Progressive Cactus 2.8.3 alignment guide](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v2.8.3/doc/progressive.md) · [Cactus 2.8.3 MAF exporter](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v2.8.3/src/cactus/maf/cactus_hal2maf.py)

```bash
cactus work/align.jobstore study.seqfile work/study.hal
chrom=NC_000001.11
mkdir -p data/discovery/maf
cactus-hal2maf "work/$chrom.jobstore" work/study.hal "data/discovery/maf/$chrom.maf" \
    --refGenome Human --refSequence "$chrom" --chunkSize 1000000 \
    --dupeMode single --noAncestors --filterGapCausingDupes
```

The final 21-species rebuild matched the GFF sequence IDs to the MAF's `Human.` prefix, extracted fourfold-degenerate sites by chromosome, merged tuple-size-three statistics, reduced to size one and fitted branch lengths on the fixed Figure 1A topology. The commands below follow the recovered calculation. Supply chromosome-specific human coding annotations with the original CDS phase and transcript grouping, the unlabelled Figure 1A Newick topology, and a one-species-per-line file of its leaf names in tree order. The six-outgroup model was reused in this final rebuild.

```bash
set -euo pipefail
mkdir -p work/4d data/discovery/models
for maf in data/discovery/maf/*.maf; do
    chrom=$(basename "$maf" .maf)
    awk 'BEGIN{FS=OFS="\t"} /^#/{print;next} {$1="Human." $1;print}' \
        "data/discovery/coding/$chrom.gff" > "work/4d/$chrom.gff"
    msa_view "$maf" --4d --features "work/4d/$chrom.gff" > "work/4d/$chrom.4d.ss"
done
species_csv=$(paste -sd, data/discovery/leaf_order.txt)
msa_view --unordered-ss --out-format SS --tuple-size 3 --aggregate "$species_csv" \
    work/4d/*.4d.ss > work/4d/all.t3.ss
msa_view --in-format SS --out-format SS --tuple-size 1 work/4d/all.t3.ss > work/4d/all.ss
phyloFit --tree data/discovery/figure1a.nwk --subst-mod REV --msa-format SS \
    --out-root work/4d/neutral21 work/4d/all.ss
tree_doctor --name-ancestors work/4d/neutral21.mod > data/discovery/models/rebuilt_21sp.mod
```

A refitted model may have different branch lengths or labels. For an independent refit, set `model_21sp` and `model_21sp_sha256` to the refitted file and its own digest after checking the labelled tree. The default digest is the one for the archived study model.

## Steps and checkpoints

| Step | Analysis | Manuscript checkpoint |
|---|---|---|
| Conservation | Subset each MAF to six outgroups. Run phastCons with expected length 45 bp, target coverage 0.3 and rho 0.3. Keep intervals ≤1,000 bp. | 1,437,604 then 1,435,417 intervals |
| Alignment completeness | For each candidate, extract the 21-species alignment. Count each species’ A/C/G/T bases including insertions relative to human and divide by human A/C/G/T bases. A ratio from 0.8 to 1.2 inclusive must hold for ≥5 of 6 outgroups including human in the group, ≥10 bats in total and ≥2 bats in each suborder. | 1,104,020 intervals |
| Exon subtraction | Build a mask from RefSeq `GCF_000001405.40-RS_2023_10`, feature `exon`. The historical mask excluded rows whose GFF3 source was `Curated Genomic`. Subtract the overlapping bases and retain each remaining segment ≥20 bp. | 1,073,085 segments then 795,134 tested CNEs |
| Acceleration | Score each tested interval using `phyloP --method LRT --mode ACC --branch ... --features ... --gff-scores` and the final 21-species model. Match GFF records to the complete tested BED. Use the GFF `pval` attribute when present, otherwise convert the reported −log10(P) score. Combine all chromosomes for one branch and apply Benjamini–Hochberg once. Select q < 0.05. | 546 ancestral BARs |

The genome-wide tested set is `results/discovery/tested_cnes.bed`. Each branch yields a BED3 of significant intervals and a TSV with coordinates, P and q. The original accession-named post-subtraction BED3 has SHA-256 `22d9c5de97a205ccb6b9259f5d5c4a40a7ebc5d148e69587db7fa9cf8893ffe7` before the 20-bp length filter. The manuscript's expanded focal alignments for RYR2-P and CAMK2D-E span additional flanking sequence. Keep the original tested interval when counting BARs or constructing the GREAT foreground.

For all 14 internal and 15 terminal branches in Figure S2 and Table S2, run `snakemake --cores 8 --use-conda discovery_all_branches`. The branch labels in the configuration were checked against the final analysis manifest (SHA-256 `b4de1a90fb5bf6ad61a081d2166747f20aa7a193fb12a493daf430523154791f`). The target writes `results/discovery/branch_counts.tsv` and applies BH separately to each branch. The default `discovery` target runs the branch IDs in `active_branches`.

## Starting with archived intermediates

To start after alignment QC, set `qualified_bed` to a path containing `{chrom}`. Supply BED3 coordinates on the same RefSeq accession as the GFF3. To start with the tested CNEs, set `tested_bed` instead. For a replay of multiple-testing correction, set both `tested_bed` and `score_gff` (containing `{branch}` and `{chrom}`) to the original complete tested set and the corresponding raw GFF scores. Pre-filter historical GFF records to the tested length range if old score files include shorter exonic-subtraction fragments. Retain every tested CNE within this range, including nonsignificant ones. Each configured chromosome must have its own input, even when it has zero tested intervals. Missing or duplicated score records stop the analysis.

The MAF first row must be the forward `Human.NC_...` reference. Species names must match `workflow/scripts/discovery/species.tsv` and the fitted models. Run on Linux or WSL. Regional QC calls taffy and PHAST for each candidate and can take substantial time on full genomes. Snakemake schedules these jobs by chromosome. The historical per-chromosome FDR shell example, which also writes GFF starts as BED starts, predates the final pooled analysis. The corrected foreground and background BEDs can be used directly by region-based enrichment tools.

## Validation

A replay of the archived 1,104,020 QC-passing regions against the archived exon mask reproduced the full post-subtraction BED byte for byte (1,073,085 rows). For INT_01, scores from the archived 795,134-row all-CNE table were reconciled with the independently archived BED and corrected again with the workflow. All 546 significant intervals matched the original foreground after normalizing the historical chr23/chr24 aliases to chrX/chrY. The largest absolute difference from the archived q values was 5.6 × 10⁻¹⁶. SHA-256 of the archived all-CNE table: `9b183b0adcd3d9099d8b1629595bd2f4e51454686d5af48f9093226e4b26d73b`. This replay starts from stored phyloP scores.

On a separate 400-bp synthetic alignment with all 21 species, Snakemake executed conservation, alignment QC, exon subtraction, branch scoring and BH correction with PHAST 1.9.9, taffy 0.0.3 and bedtools 2.31.1. The synthetic exon at 1-based bases 191–210 split the CNE into BED intervals [0,190) and [210,400). Use `python -m unittest discover -s tests/discovery` for the small regressions covering completeness, coordinate conventions, pooled BH, strict thresholding and missing or duplicate records.
