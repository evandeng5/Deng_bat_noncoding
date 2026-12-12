# Heart RNA-seq from FASTQ

Use the optional raw-read route to regenerate the Salmon inputs consumed by the six-species expression workflow. The 28 run accessions come from Table S6. ENA run metadata describe 25 paired-end libraries and three single-end dog libraries (DRR093572–DRR093574). Each row of `config/reads_samples.tsv` supplies the species, layout and read paths. A single-end sample uses a dash in the `r2` field. [ENA run metadata](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=DRR093572&result=read_run&fields=run_accession,scientific_name,library_layout&format=tsv)

Supply local FASTQs and one matching decoy-aware Salmon index per species. Use RefSeq GCF_021234435.1 (*Artibeus jamaicensis*), GCF_036562045.2 (*Rhinolophus sinicus*), GCF_014108235.1 (*Myotis myotis*), GCF_000001405.40 (human), GCF_011100685.1 (dog) and GCF_002863925.1 (horse). Each index must correspond to the same transcript annotation used by the expression module. The historical index helper shows the transcript-plus-genome decoy construction and k = 31. Its default working filenames are shared across invocations, so each build needs its own working directory. [Historical Salmon helper](../1.RNA_seq/0.salmon_sa_pipeline.sh)

```bash
# Stop after fastp QC and transcript quantification.
snakemake --cores 8 --use-conda reads --configfile config/reads.yaml
# Continue through transcript import and the species-blocked model.
snakemake --cores 8 --use-conda expression --configfile config/reads.yaml
```

fastp 1.3.3 retains reads of at least 60 nt (paired) or 25 nt (single). Salmon 1.10.3 uses selective alignment and automatic library detection (`-l A`). The workflow retains each library's `quant.sf`, Salmon command and metadata, fastp JSON/HTML and combined process log under `results/expression/from_reads/{species}/{sample}/`. The original per-library commands and indexes have incomplete archival coverage, especially for human. This route reconstructs the described processing. The archived matrix route is available for checking the reported model against its original input. [Expression model and input formats](expression.md)
