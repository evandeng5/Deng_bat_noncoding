MOTIFS = config.get("motifs", {})
MOTIF_LOCI = ("RYR2-P", "CAMK2D-E")
MOTIF_SCRIPT = workflow.source_path("../scripts/motifs/windows.py")
MOTIF_SPECIES = workflow.source_path("../scripts/discovery/species.tsv")


def motif_setting(key):
    return lambda wc: MOTIFS["loci"][wc.locus][key]


def motif_maf(wc):
    locus = MOTIFS["loci"][wc.locus]
    if "maf" in locus:
        return locus["maf"]
    chrom = locus["human_src"].split(".", 1)[1]
    pattern = config.get("discovery", {}).get("maf", "data/discovery/maf/{chrom}.maf")
    return pattern.format(chrom=chrom)


def motif_alignment(wc):
    mode = MOTIFS.get("input_type", "maf")
    if mode == "maf":
        return f"results/motifs/{wc.locus}/aligned.fa"
    if mode == "aligned":
        return MOTIFS["loci"][wc.locus]["aligned"]
    raise ValueError("motifs.input_type must be 'maf' or 'aligned'")


rule motifs:
    input:
        expand("results/motifs/{locus}/{background}/mapped_hits.tsv",
               locus=MOTIF_LOCI, background=("nrdb", "uniform"))


rule motif_extract_window:
    input:
        maf=motif_maf,
        species=MOTIF_SPECIES,
        script=MOTIF_SCRIPT,
    output:
        "results/motifs/{locus}/aligned.fa"
    params:
        src=motif_setting("human_src"),
        start=motif_setting("start"),
        end=motif_setting("end"),
    shell:
        "python {input.script:q} extract {input.maf:q} {input.species:q} "
        "{params.src:q} {params.start} {params.end} {output:q}"


rule motif_prepare_window:
    input:
        alignment=motif_alignment,
        species=MOTIF_SPECIES,
        script=MOTIF_SCRIPT,
    output:
        fasta="results/motifs/{locus}/scan.fa",
        columns="results/motifs/{locus}/columns.tsv",
    params:
        n_species=motif_setting("species_count"),
        width=lambda wc: MOTIFS["loci"][wc.locus]["end"] - MOTIFS["loci"][wc.locus]["start"] + 1,
    shell:
        "python {input.script:q} prepare {input.alignment:q} {input.species:q} "
        "{params.n_species} {params.width} {output.fasta:q} {output.columns:q}"


rule motif_scan:
    input:
        fasta="results/motifs/{locus}/scan.fa",
        database=lambda wc: MOTIFS["database"],
        script=MOTIF_SCRIPT,
    output:
        "results/motifs/{locus}/{background}/fimo.tsv"
    wildcard_constraints:
        background="nrdb|uniform"
    conda:
        "../envs/motifs.yaml"
    shell:
        "python {input.script:q} check-db {input.database:q} && "
        "fimo --bgfile --{wildcards.background}-- --text --thresh 0.005 "
        "{input.database:q} {input.fasta:q} > {output:q}"


rule motif_remap:
    input:
        hits="results/motifs/{locus}/{background}/fimo.tsv",
        columns="results/motifs/{locus}/columns.tsv",
        script=MOTIF_SCRIPT,
    output:
        "results/motifs/{locus}/{background}/mapped_hits.tsv"
    shell:
        "python {input.script:q} remap {input.hits:q} {input.columns:q} {output:q}"
