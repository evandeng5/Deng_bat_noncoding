ANNOT = config["annotation"]


rule bar_annotations:
    input:
        screen="results/annotation/screen.tsv",
        genes="results/enrichment/bar_genes.tsv",
        script="workflow/scripts/bar_annotations.py"
    output:
        "results/annotation/ancestral_bars.tsv"
    shell:
        "python {input.script:q} {input.screen:q} {input.genes:q} {output:q}"


rule ccre:
    input:
        bars=ANNOT["bars"],
        screen=ANNOT["screen"],
        script="workflow/scripts/ccre_overlap.py"
    output:
        detail="results/annotation/screen.tsv",
        counts="results/annotation/screen_counts.tsv"
    params:
        digest=ANNOT["screen_sha256"]
    shell:
        "python {input.script:q} {input.bars:q} {input.screen:q} {output.detail:q} {output.counts:q} --sha256 {params.digest:q}"


rule enrichment:
    input:
        bars=ANNOT["bars"],
        cnes=ANNOT["cnes"],
        script="workflow/scripts/enrichment.R"
    output:
        expand("results/enrichment/{name}", name=["all_terms.tsv", "enriched.tsv", "representatives.tsv", "bar_genes.tsv", "session.txt"])
    conda:
        "../envs/enrichment.yaml"
    threads: 4
    shell:
        "Rscript {input.script:q} {input.bars:q} {input.cnes:q} results/enrichment {threads}"
