# Cardiac RNA-seq, Figure 3G and 3N

The analysis compares 12 bat and 16 non-bat cardiac libraries across six species. Each dot represents one library. The two *Myotis myotis* libraries derive from the same individual. The model estimates the bat-minus-non-bat group effect and accounts for correlation among libraries from the same species.

| Species | Group | Libraries | RefSeq assembly |
|---|---|---:|---|
| *Artibeus jamaicensis* | Bat | 6 | GCF_021234435.1 |
| *Rhinolophus sinicus* | Bat | 4 | GCF_036562045.2 |
| *Myotis myotis* | Bat | 2 | GCF_014108235.1 |
| *Homo sapiens* | Non-bat | 9 | GCF_000001405.40 |
| *Canis lupus familiaris* | Non-bat | 3 | GCF_011100685.1 |
| *Equus caballus* | Non-bat | 4 | GCF_002863925.1 |

All 28 run accessions from Table S6 are in [the library manifest](../config/expression_samples.tsv).

## Run

Choose an input mode in [config/expression.yaml](../config/expression.yaml) and run from the repository root.

```sh
snakemake --cores 1 --use-conda expression
```

* **archive** uses the v14 `phylo_data.rds` count and effective-length matrices. Supply the archive at the configured path. Its SHA-256 is `f26770c7dd97d4ba5efeb05698a1367d69e7f82ff2adddb2d29494359f97def9`. The fitted result is unnecessary for running the model.
* **salmon** takes 28 transcript-level `quant.sf` files and the six matching RefSeq GFF3 annotations. Set the quantification and GFF path patterns in the config. The workflow creates per-species transcript-to-symbol maps from the mRNA/transcript records and their parent genes. To supply existing maps, set `mapping_pattern` to TSVs with `transcript_id` and `gene_symbol` columns matching the Salmon index. The importer uses tximport 1.30.0 (`countsFromAbundance="no"`, version stripping), intersects upper-case symbols across species and retains the rounded estimated counts and gene effective lengths. RYR2 and CAMK2D were checked separately against NCBI Orthologs. The expected intersection contains 13,595 symbols.

The manuscript reports fastp 1.3.3 with minimum lengths of 60 nt for paired-end and 25 nt for single-end reads, and Salmon 1.10.3 selective alignment with automatic library detection. The historical [Salmon helper](../1.RNA_seq/0.salmon_sa_pipeline.sh) starts from trimmed reads. Per-library quantification commands and quantifications have incomplete archival coverage for the human panel. A rerun from FASTQ would also need the transcript and decoy references actually used to build each index.

## Statistics and outputs

* `results/expression/limma.tsv` gives bat-minus-non-bat log₂ fold change, raw P and BH-adjusted P for every shared symbol. The workflow follows the executed compcodeR 1.46.0 `lengthNorm.limma` code. TMM is calculated on counts divided by effective lengths. For each library, the model uses log₂[10⁶ × ((count + 0.5) / length) / (sum(count / length) × TMM + 1)]. limma estimates within-species correlation with `duplicateCorrelation`, fits the blocked group contrast, then applies empirical Bayes moderation. BH covers all 13,595 genes.
* `results/expression/figure3.tsv` gives 56 points and their corresponding model q values. Each displayed value is log₂(1 + TPM / TMM factor). Here, TPM uses rates summed across the shared-symbol matrix, and TMM is estimated on the original count matrix.

The archived scripts in [1.RNA_seq](../1.RNA_seq/) also include an earlier one-to-one orthogroup analysis using length-scaled TPM counts and DESeq2. Its statistical design and gene universe differ from the analysis reported in the current manuscript.

## Validation against the study archive

The refit matched the archived v14 fit across 13,595 genes. Maximum absolute differences were 2.0 × 10⁻¹⁴ for log₂ fold change, 8.6 × 10⁻¹⁵ for raw P and 1.1 × 10⁻¹⁴ for BH-adjusted P. All 56 plot coordinates agreed within 4.5 × 10⁻¹⁴. The validation used R 4.4.3 on Windows with edgeR 4.8.2 and limma 3.66.0. The archived analysis used R 4.5.2 on Linux with the same edgeR and limma versions.

| Gene | log₂ fold change | BH-adjusted P |
|---|---:|---:|
| RYR2 | −1.615914 | 0.02609554 |
| CAMK2D | −1.210941 | 0.02589938 |

With a local copy of the archived fit and plot data, run the regression check after the workflow finishes.

```sh
Rscript tests/expression/verify_archive.R results/expression/limma.tsv \
  results/expression/figure3.tsv /path/to/phylo_data_lengthNorm.limma.rds \
  /path/to/v14_plot_data_long.tsv
```

The numerical validation begins at the archived count and length matrices. The original FASTQ-to-quantification stage has not been rerun for this release.
