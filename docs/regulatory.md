# Cardiac chromatin and reporter assays

The `regulatory` target produces strand-oriented ATAC coverage tables (Figure 3B/I), a same-domain test for the two loci (Figure S3), and nested reporter comparisons (Figure 3E/F/L/M). Each endpoint can also run independently. Supply the paths in `config/regulatory.yaml` and run from the repository root on Linux.

```bash
snakemake --cores 8 --use-conda regulatory
snakemake --cores 1 results/regulatory/reporter/nested_tests.tsv
snakemake --cores 1 results/regulatory/hic/domain_membership.tsv
```

## ATAC coverage

Supply paired FASTQs and the plain FASTA for each assembly. Reads are trimmed with Trim Galore in paired Nextera mode, mapped with BWA-MEM `-M`, name-sorted, processed with `fixmate -m`, coordinate-sorted and duplicate-marked. SAMtools selects proper pairs at MAPQ ≥30 with `-f 2 -F 1796`. The latter excludes unmapped, secondary, QC-failed and duplicate records. It leaves the supplementary bit unmasked. The public legacy Python script used Picard, Tn5 shifts and peak calling, assumed trimmed filenames after `fasterq-dump`, and caught command errors without terminating. It did not generate the RPGC tracks in Figure 3. [SAMtools flag definitions](https://www.htslib.org/doc/samtools-flags.html)

| Run | Assembly | Contig excluded from the displayed track | RPGC denominator (bp) | Mates |
| --- | --- | --- | ---: | --- |
| ERR13866129, *P. pygmaeus* | GCA_949987585.2 | CATLKC020000251.1 (nuclear) | 1,900,276,856 | Both |
| ERR13947460, *M. schreibersii* | GCF_964146895.1 | NW_027669692.1 (nuclear) | 1,850,590,334 | Both |
| ERR13866154, *R. hipposideros* | GCF_964194185.1 | NW_027669499.1 (mitochondrial) | 2,171,328,640 | First (`--samFlagInclude 64`) |

The first two historical runs inferred the mitochondrial contig from scaffold length. They removed one nuclear scaffold each and retained the annotated mitochondrial sequence (OX465325.2 and NW_027669850.1, respectively). The config lists the actual exclusions so that the display can be reconstructed. Replacing them changes the analysis. The denominator is the total length of the matching assembly. deepTools generates 25-bp RPGC tracks using `--extendReads --centerReads`.

Supply the human processed GRCh38 BigWig (file MD5 `fccdd86e904a9ce147fb4cf9ce4653d2`). It is the left-ventricular cardiomyocyte pseudobulk from the 51-year-old female donor, reported under SRR38847004 in Table S5. The unit is fold change over control. [ENCODE annotation](https://www.encodeproject.org/annotations/ENCSR933MZD/) · [ENCFF827YBL](https://www.encodeproject.org/files/ENCFF827YBL/)

The interval coordinates are BED0 and specify the human reporter inserts (349 bp and 212 bp) and the mapped bat homologs used to center the profiles. These spans differ from the discovery and motif intervals. Each TSV contains 32 exact 250-bp BigWig means per 8-kb window, ordered to match the displayed strand. A bin with no observations is displayed as zero and flagged with `has_data=0`. The data support local within-track interpretation. Human and bat tracks use different units and independent vertical scales. A signal bin alone does not establish a called peak.

## Heart Hi-C

The original public R script draws one hard-coded CAMK2D view from prepared files. The `regulatory_hic_matrix` target reconstructs contact matrices from *Myotis nattereri* ERR13363410 using the recovered sample-specific HiC-Pro 3.1.0 configuration. Supply HiC-Pro on PATH, paired gzipped FASTQs, the GCA_964212035.2 Bowtie2 index, matching chromosome sizes and the Arima v2 fragment BED. The script stages these assets and retains the valid pairs, 10-kb ICE-normalized sparse matrix and bin definitions. This target can require substantial temporary space for alignments and multiple matrix resolutions. [HiC-Pro 3.1.0](https://github.com/nservant/HiC-Pro/tree/v3.1.0)

```bash
snakemake --cores 16 regulatory_hic_matrix
```

For the Figure S3 same-domain test, supply the archived hicFindTADs BED used to draw the figure. The recorded HiCExplorer settings include 10-kb bins, 100–400-kb depths and a 20-kb step. The executed boundary significance and multiple-testing options remain unresolved, so the matrix and archived-domain targets have separate entry points. The membership check requires the entire mapped BAR and gene span to be inside the same called domain, accounting for the 1-based GFF gene interval. The two archived projected BAR spans are specific to this bat assembly. The RYR2-P placement had MAPQ 7 and was extrapolated from a flanking alignment. Sharing a 10-kb-resolution domain supplies chromatin context, while direct physical contact requires separate evidence.

## Reporter comparisons

Supply the original Prism 10 project at the configured local path. The script reads the four aggregate nested-analysis input sheets by stable sheet identifiers. It uses three experiment means per species construct and compares three bat species with human and cattle. The resulting table includes the two-sided test recalculated from those values and the analysis result stored by Prism. Normalization of raw reader channels and the independence of experimental batches are upstream laboratory steps.

For the balanced design, the between-species and within-species mean squares give the restricted maximum-likelihood variance estimates. When the estimated species variance reaches zero, the model pools the residual sum of squares across observations. Each comparison uses three denominator degrees of freedom. The recalculation from the original project gave P = 0.0244 and 0.0044 for RYR2-P in PEAKrapid and PaKiT, and 0.0575 and 0.0508 for CAMK2D-E in those cells. The PaKiT RYR2-P comparison reached the zero-variance boundary. These comparisons concern whole reporter inserts in vitro.
