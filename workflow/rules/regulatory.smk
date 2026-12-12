REG = config.get("regulatory", {})
REG_OUT = "results/regulatory"


def reg_sample(field):
    return lambda wc: REG["atac"][wc.run][field]


rule regulatory:
    input:
        expand(REG_OUT + "/atac/{run}.bins.tsv", run=REG.get("figure3_loci", {})),
        REG_OUT + "/hic/domain_membership.tsv",
        REG_OUT + "/reporter/nested_tests.tsv",


rule regulatory_atac_reference:
    input:
        reg_sample("reference")
    output:
        amb=REG_OUT + "/ref/{run}/genome.amb",
        ann=REG_OUT + "/ref/{run}/genome.ann",
        bwt=REG_OUT + "/ref/{run}/genome.bwt",
        pac=REG_OUT + "/ref/{run}/genome.pac",
        sa=REG_OUT + "/ref/{run}/genome.sa",
        fai=REG_OUT + "/ref/{run}/genome.fai",
        bed=REG_OUT + "/ref/{run}/retained.bed",
    params:
        prefix=REG_OUT + "/ref/{run}/genome",
        exclude=reg_sample("exclude_contig"),
        expected=reg_sample("assembly_length"),
    conda: "../envs/regulatory-atac.yaml"
    shell:
        r"""
        samtools faidx --fai-idx {output.fai:q} {input:q}
        awk -v excluded={params.exclude:q} -v expected={params.expected} '
          {{ total += $2 }}
          $1 == excluded {{ found++; next }}
          {{ print $1 "\t0\t" $2 }}
          END {{ if (found != 1 || total != expected) {{
            print "Assembly length or excluded contig mismatch" > "/dev/stderr"; exit 1
          }} }}
        ' {output.fai:q} > {output.bed:q}
        bwa index -p {params.prefix:q} {input:q}
        """


rule regulatory_atac_trim:
    input:
        r1=reg_sample("r1"),
        r2=reg_sample("r2")
    output:
        r1=temp(REG_OUT + "/trimmed/{run}/{run}_val_1.fq.gz"),
        r2=temp(REG_OUT + "/trimmed/{run}/{run}_val_2.fq.gz"),
    params:
        folder=REG_OUT + "/trimmed/{run}"
    threads: 2
    conda: "../envs/regulatory-atac.yaml"
    shell:
        "trim_galore --paired --nextera --gzip --cores {threads} --basename {wildcards.run:q} "
        "--output_dir {params.folder:q} {input.r1:q} {input.r2:q}"


rule regulatory_atac_filter:
    input:
        reads=rules.regulatory_atac_trim.output,
        indexes=rules.regulatory_atac_reference.output,
        bed=rules.regulatory_atac_reference.output.bed,
    output:
        bam=temp(REG_OUT + "/atac/{run}.bam"),
        bai=temp(REG_OUT + "/atac/{run}.bam.bai"),
    params:
        prefix=REG_OUT + "/ref/{run}/genome",
        rg=lambda wc: r"@RG\tID:{s}\tSM:{s}\tLB:{s}\tPL:ILLUMINA".format(s=wc.run),
    threads: 8
    conda: "../envs/regulatory-atac.yaml"
    shell:
        r"""
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        bwa mem -M -R {params.rg:q} -t {threads} {params.prefix:q} {input.reads:q} |
          samtools sort -n -T "$tmp/n" -o "$tmp/name.bam" -
        samtools fixmate -m "$tmp/name.bam" "$tmp/mate.bam"
        samtools sort -T "$tmp/c" -o "$tmp/coord.bam" "$tmp/mate.bam"
        samtools markdup "$tmp/coord.bam" - |
          samtools view -bh -q 30 -f 2 -F 1796 -L {input.bed:q} - > {output.bam:q}
        samtools index {output.bam:q} {output.bai:q}
        """


rule regulatory_atac_bigwig:
    input:
        bam=rules.regulatory_atac_filter.output.bam,
        bai=rules.regulatory_atac_filter.output.bai,
    output: REG_OUT + "/atac/{run}.RPGC.bw"
    params:
        size=reg_sample("assembly_length"),
        mate=lambda wc: "--samFlagInclude 64" if REG["atac"][wc.run]["first_mate"] else "",
    threads: 4
    conda: "../envs/regulatory-atac.yaml"
    shell:
        "bamCoverage -b {input.bam:q} -o {output:q} --binSize 25 --normalizeUsing RPGC "
        "--effectiveGenomeSize {params.size} --extendReads --centerReads {params.mate} "
        "--numberOfProcessors {threads}"


rule regulatory_atac_bins:
    input:
        bw=lambda wc: REG["human_bigwig"] if wc.run == "Human" else REG_OUT + "/atac/" + wc.run + ".RPGC.bw"
    output: REG_OUT + "/atac/{run}.bins.tsv"
    params:
        intervals=lambda wc: REG["figure3_loci"][wc.run],
        unit=lambda wc: "fold_change_over_control" if wc.run == "Human" else "RPGC",
    conda: "../envs/regulatory-atac.yaml"
    script: "../scripts/regulatory/coverage_bins.py"


rule regulatory_hic_membership:
    input: lambda wc: REG["hic_domains"]
    output: REG_OUT + "/hic/domain_membership.tsv"
    params: loci=lambda wc: REG["hic_loci"]
    script: "../scripts/regulatory/domain_membership.py"


rule regulatory_reporter:
    input: lambda wc: REG["reporter_prism"]
    output: REG_OUT + "/reporter/nested_tests.tsv"
    script: "../scripts/regulatory/reporter_tests.py"


# Raw matrix reconstruction is independent of the archived domain-call route.
rule regulatory_hic_matrix:
    input:
        r1=lambda wc: REG["hic_raw"]["r1"],
        r2=lambda wc: REG["hic_raw"]["r2"],
        sizes=lambda wc: REG["hic_raw"]["sizes"],
        fragments=lambda wc: REG["hic_raw"]["fragments"],
        index=lambda wc: [REG["hic_raw"]["index_prefix"] + "." + suffix + ".bt2"
                          for suffix in ("1", "2", "3", "4", "rev.1", "rev.2")],
        template=workflow.source_path("../scripts/regulatory/hicpro_config.txt"),
    output:
        pairs=REG_OUT + "/hic/ERR13363410.allValidPairs",
        matrix=REG_OUT + "/hic/ERR13363410_10000_iced.matrix",
        bins=REG_OUT + "/hic/ERR13363410_10000_abs.bed",
    params: executable=lambda wc: REG["hic_raw"]["executable"]
    threads: 16
    script: "../scripts/regulatory/hicpro_matrices.py"
