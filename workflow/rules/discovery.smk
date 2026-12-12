# File paths may be replaced in a local copy of config/discovery.yaml.
D = config.get("discovery", {})
D_CHROMS = list(D.get("chromosomes", {}))
D_BRANCHES = list(D.get("branches", {}))
D_ACTIVE = D.get("active_branches", D_BRANCHES)
D_WORK = "results/discovery/work"
D_QC_SCRIPT = workflow.source_path("../scripts/discovery/qualified.py")
D_EXON_SCRIPT = workflow.source_path("../scripts/discovery/prepare_exons.py")
D_AGGREGATE = workflow.source_path("../scripts/discovery/aggregate.py")
D_SPECIES = workflow.source_path("../scripts/discovery/species.tsv")


def discovery_input(key, fallback):
    return lambda wc: D.get(key, fallback).format(**dict(wc))


def discovery_generation_targets(wc):
    if not D_CHROMS or not D_ACTIVE or not set(D_ACTIVE).issubset(D_BRANCHES):
        raise ValueError("Load config/discovery.yaml and set the discovery inputs")
    aliases = list(D["chromosomes"].values())
    if len(set(aliases)) != len(aliases):
        raise ValueError("Chromosome aliases in discovery.chromosomes must be unique")
    return ["results/discovery/tested_cnes.bed",
            *expand("results/discovery/{branch}.bars.bed", branch=D_ACTIVE)]


def discovery_chrom_input(key, fallback):
    return [D.get(key, fallback).format(chrom=chrom) for chrom in D_CHROMS]


def discovery_scores(wc):
    pattern = D.get("score_gff", D_WORK + "/scores/{branch}/{chrom}.gff")
    return [pattern.format(branch=wc.branch, chrom=chrom) for chrom in D_CHROMS]


rule discovery:
    input: discovery_generation_targets


rule discovery_all_branches:
    input: "results/discovery/branch_counts.tsv"


rule discovery_branch_counts:
    input: expand("results/discovery/{branch}.bars.bed", branch=D_BRANCHES)
    output: "results/discovery/branch_counts.tsv"
    run:
        with open(output[0], "w") as table:
            table.write("branch\tphyloP_label\tsignificant_intervals\n")
            for branch, bed in zip(D_BRANCHES, input):
                with open(bed) as intervals:
                    count = sum(1 for _ in intervals)
                table.write(f"{branch}\t{D['branches'][branch]}\t{count}\n")


rule discovery_outgroup_list:
    input: D_SPECIES
    output: D_WORK + "/outgroup.txt"
    shell: """awk -F '\t' '$1 == "outgroup" {{print $2}}' {input:q} > {output:q}"""


rule discovery_conserved:
    input:
        maf=discovery_input("maf", "data/discovery/maf/{chrom}.maf"),
        species=D_WORK + "/outgroup.txt",
        model=lambda wc: D["model_6sp"]
    output:
        maf=temp(D_WORK + "/six_species/{chrom}.maf"),
        conserved=D_WORK + "/conserved/{chrom}.bed"
    conda: "../envs/discovery.yaml"
    shell:
        "mafSpeciesSubset {input.maf:q} {input.species:q} {output.maf:q} && "
        "phastCons {output.maf:q} {input.model:q} --target-coverage 0.3 "
        "--expected-length 45 --rho 0.3 --msa-format MAF --seqname {wildcards.chrom:q} "
        "--most-conserved {output.conserved:q} > /dev/null"


rule discovery_index:
    input: discovery_input("maf", "data/discovery/maf/{chrom}.maf")
    output:
        maf=temp(D_WORK + "/indexed/{chrom}.maf"),
        index=temp(D_WORK + "/indexed/{chrom}.maf.tai")
    conda: "../envs/discovery.yaml"
    shell:
        'ln -sf "$(realpath {input:q})" {output.maf:q} && taffy index -i {output.maf:q}'


rule discovery_completeness:
    input:
        maf=D_WORK + "/indexed/{chrom}.maf",
        index=D_WORK + "/indexed/{chrom}.maf.tai",
        species=D_SPECIES,
        bed=D_WORK + "/conserved/{chrom}.bed",
        code=D_QC_SCRIPT
    output:
        bed=D_WORK + "/qualified/{chrom}.bed",
        qc=D_WORK + "/qc/{chrom}.tsv"
    conda: "../envs/discovery.yaml"
    shell:
        "python {input.code:q} --maf {input.maf:q} --candidates {input.bed:q} "
        "--chrom {wildcards.chrom:q} --species {input.species:q} --bed {output.bed:q} --qc {output.qc:q}"


rule discovery_exon_mask:
    input: gff=lambda wc: D["refseq_gff"], code=D_EXON_SCRIPT
    output: D_WORK + "/exons.bed"
    params: chromosomes=D_CHROMS
    conda: "../envs/discovery.yaml"
    shell: "python {input.code:q} {input.gff:q} {output:q} {params.chromosomes:q}"


rule discovery_cnes:
    input:
        qualified=discovery_input("qualified_bed", D_WORK + "/qualified/{chrom}.bed"),
        exons=D_WORK + "/exons.bed"
    output: D_WORK + "/tested/{chrom}.bed"
    conda: "../envs/discovery.yaml"
    shell:
        """bedtools subtract -a {input.qualified:q} -b {input.exons:q} | """
        """awk 'BEGIN {{OFS="\t"}} $3-$2>=20 && $3-$2<=1000 {{print $1,$2,$3}}' > {output:q}"""


rule discovery_tested_background:
    input:
        beds=lambda wc: discovery_chrom_input("tested_bed", D_WORK + "/tested/{chrom}.bed"),
        code=D_AGGREGATE
    output: "results/discovery/tested_cnes.bed"
    params: chromosomes=D_CHROMS, aliases=list(D.get("chromosomes", {}).values())
    shell:
        "python {input.code:q} --chromosomes {params.chromosomes:q} --aliases {params.aliases:q} "
        "--beds {input.beds:q} --background {output:q}"


rule discovery_model:
    input: model=lambda wc: D["model_21sp"]
    output: D_WORK + "/21sp-model.sha256"
    params: expected=lambda wc: D.get("model_21sp_sha256")
    run:
        import hashlib
        from pathlib import Path
        digest = hashlib.sha256(Path(input.model).read_bytes()).hexdigest()
        if params.expected and digest != params.expected:
            raise ValueError(f"Unexpected 21-species model SHA-256: {digest}")
        Path(output[0]).write_text(digest + "\n")


rule discovery_phylop:
    input:
        bed=discovery_input("tested_bed", D_WORK + "/tested/{chrom}.bed"),
        maf=discovery_input("maf", "data/discovery/maf/{chrom}.maf"),
        model=lambda wc: D["model_21sp"],
        checksum=D_WORK + "/21sp-model.sha256"
    output: D_WORK + "/scores/{branch}/{chrom}.gff"
    params: branch=lambda wc: D["branches"][wc.branch]
    conda: "../envs/discovery.yaml"
    shell:
        "if test -s {input.bed:q}; then phyloP --method LRT --mode ACC "
        "--branch {params.branch:q} --msa-format MAF --features {input.bed:q} --gff-scores "
        "{input.model:q} {input.maf:q} > {output:q}; else : > {output:q}; fi"


rule discovery_correct_branch:
    input:
        beds=lambda wc: discovery_chrom_input("tested_bed", D_WORK + "/tested/{chrom}.bed"),
        gffs=discovery_scores,
        code=D_AGGREGATE
    output: bars="results/discovery/{branch}.bars.bed", table="results/discovery/{branch}.all.tsv"
    params: chromosomes=D_CHROMS, aliases=list(D.get("chromosomes", {}).values())
    shell:
        "python {input.code:q} --chromosomes {params.chromosomes:q} --aliases {params.aliases:q} "
        "--beds {input.beds:q} --gffs {input.gffs:q} --bars {output.bars:q} --table {output.table:q}"
