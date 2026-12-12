"""Manuscript analyses. Run from the repository root on Linux or WSL2."""
configfile: "config/discovery.yaml"
configfile: "config/annotation.yaml"
configfile: "config/motifs.yaml"
configfile: "config/expression.yaml"
configfile: "config/regulatory.yaml"

include: "workflow/rules/discovery.smk"
include: "workflow/rules/annotation.smk"
include: "workflow/rules/motifs.smk"
include: "workflow/rules/gaps.smk"
include: "workflow/rules/expression.smk"
include: "workflow/rules/reads.smk"
include: "workflow/rules/regulatory.smk"


rule all:
    default_target: True
    input:
        discovery_generation_targets,
        rules.enrichment.output,
        rules.ccre.output,
        rules.bar_annotations.output,
        rules.motifs.input,
        rules.gaps.input,
        rules.expression.input,
        rules.regulatory.input
