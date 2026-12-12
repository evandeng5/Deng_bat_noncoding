# Accelerated noncoding evolution in the bat heart

This repository accompanies *Accelerated Evolution of Cis-Regulatory Elements Tunes Cardiac Calcium Homeostasis in Bats*. We used 15 bat and six outgroup mammalian genomes to identify conserved noncoding elements with accelerated substitution rates on the ancestral bat branch. We then linked these intervals to genes and regulatory annotations, and examined two candidates near **RYR2** and **CAMK2D** using motif predictions, heart chromatin profiles, comparative cardiac RNA-seq and reporter assays.

The analysis identified **546 ancestral bat accelerated regions (BARs) among 795,134 tested intervals**. Both genes showed lower cardiac expression in the sampled bats. RYR2-P reporter activity was lower for bat orthologs in both cell lines. CAMK2D-E showed the same direction, with two-sided P values of 0.0575 and 0.0508. The reporter experiments compared whole orthologous inserts.

## Run the workflow

From the repository root under Linux or WSL2, create the runner environment and check the installed workflow. Snakemake builds a separate software environment for each rule that requires specialist tools.

```bash
conda env create -f environment.yaml
conda activate bat-bars
snakemake --list-target-rules
python tests/smoke.py
```

The smoke test runs discovery and cCRE annotation on small synthetic inputs in a temporary directory. To run study analyses, supply the biological inputs described below. Set paths in the module configs, or specify overrides in `config/local.yaml`. Preview the jobs for one target with `-n`, then run it. The `all` target requests the configured discovery branches, enrichment, cCRE overlaps, both motif windows, cardiac expression and Figure 3/S3 regulatory endpoints.

```bash
snakemake -n --cores 4 --configfile config/local.yaml -- expression
snakemake --cores 4 --use-conda --configfile config/local.yaml -- expression
# With paths already set in config/*.yaml
snakemake --cores 8 --use-conda all
```

| Target | Entry point and principal output |
|---|---|
| [`discovery`](docs/discovery.md) | Human-anchored MAFs, neutral models and RefSeq exons → tested CNEs and per-branch BEDs. Archived chromosome scores can enter at genome-wide BH. Use `discovery_all_branches` for the 29 Table S2 branches. |
| [`enrichment` and `ccre`](docs/annotation.md) | Tested background and ancestral BARs → GREAT associations, enriched GO terms and cluster representatives. The versioned SCREEN v3 BED provides cCRE overlaps. |
| [`bar_annotations`](docs/annotation.md) | Join GREAT and SCREEN outputs at exact tested coordinates to produce the Table S4 gene and cCRE annotations. |
| [`motifs`](docs/motifs.md) and [`gaps`](docs/annotation.md) | Two orthologous alignment windows → FIMO hits mapped to alignment columns and bat-shared gap counts in the two displayed subregions. |
| [`expression`](docs/expression.md) | Six-species heart count/effective-length matrices or 28 Salmon quantifications → species-blocked limma results and the 56 plotted values. An [optional FASTQ route](docs/reads.md) performs trimming and selective alignment. |
| [`regulatory`](docs/regulatory.md) | Bat ATAC-seq, human ENCODE signal, archived Hi-C domains and Prism analysis inputs → locus profiles, domain membership and nested reporter tests. `regulatory_hic_matrix` also constructs the 10-kb contact matrix from Hi-C reads. |

Table S1 in the manuscript identifies the genome assemblies, S5 the chromatin data, and S6 the RNA libraries. The expression manifest includes the public run IDs. The repository distributes code and configuration. Locally supplied alignments, fitted models, sequencing data and the Prism project are identified in the module guides.

## Correspondence with the manuscript

The numbered directories contain the original public scripts. Their last pre-workflow revision is [debb52a](https://github.com/evandeng5/Deng_bat_noncoding/tree/debb52a26c461395a86ca62c1ea6a903062469c5). The Snakemake entry points follow the final analysis records. The distinction matters in particular for the phyloP testing family, the cross-species expression model, and the ATAC tracks used in the figure.

The audit records which results were recomputed from study inputs, which reference files and commands matter, and where the archived results differ from the manuscript. [Results of the code and methods audit](docs/audit.md)
