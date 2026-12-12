import csv

EXPRESSION = config.get("expression", {})
EXPR_SAMPLES = EXPRESSION.get("samples", "config/expression_samples.tsv")
EXPR_QUANT = EXPRESSION.get("quant_pattern", "data/expression/quants/{species}/{sample}/quant.sf")
EXPR_MAPPING = EXPRESSION.get("mapping_pattern", "results/expression/maps/{species}.tsv")


def expression_manifest():
    with open(EXPR_SAMPLES, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def expression_quantifications(wildcards):
    return [EXPR_QUANT.format(**row) for row in expression_manifest()]


def expression_mappings(wildcards):
    species = sorted({row["species"] for row in expression_manifest()})
    return [EXPR_MAPPING.format(species=name) for name in species]


def expression_input(wildcards):
    mode = EXPRESSION.get("input_type", "archive")
    if mode == "archive":
        return EXPRESSION.get("archive", "data/expression/phylo_data.rds")
    if mode == "salmon":
        return "results/expression/shared_matrices.rds"
    raise ValueError("expression.input_type must be 'archive' or 'salmon'")


rule expression:
    input:
        "results/expression/limma.tsv",
        "results/expression/figure3.tsv",


rule expression_map_refseq:
    input:
        gff=lambda wc: EXPRESSION.get("gff_pattern", "data/expression/annotations/{species}.gff.gz").format(species=wc.species),
        script="workflow/scripts/expression/map_refseq.py",
    output:
        "results/expression/maps/{species}.tsv",
    shell:
        "python {input.script:q} {input.gff:q} {output:q}"


rule expression_import_salmon:
    input:
        samples=EXPR_SAMPLES,
        quants=expression_quantifications,
        maps=expression_mappings,
        script="workflow/scripts/expression/import_salmon.R",
    output:
        "results/expression/shared_matrices.rds",
    conda:
        "../envs/expression_import.yaml"
    shell:
        "Rscript --vanilla {input.script:q} {input.samples:q} {output:q} "
        "{input.quants:q} {input.maps:q}"


rule expression_fit:
    input:
        data=expression_input,
        samples=EXPR_SAMPLES,
        script="workflow/scripts/expression/fit.R",
    output:
        model="results/expression/limma.tsv",
        plot="results/expression/figure3.tsv",
    conda:
        "../envs/expression.yaml"
    shell:
        "Rscript --vanilla {input.script:q} {input.data:q} {input.samples:q} "
        "{output.model:q} {output.plot:q}"
