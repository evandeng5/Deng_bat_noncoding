DISPLAY_START_END = {"RYR2-P": (237042105, 237042169), "CAMK2D-E": (113760236, 113760293)}


rule gaps:
    input:
        expand("results/gaps/{locus}/summary.tsv", locus=DISPLAY_START_END)


rule count_displayed_gaps:
    input:
        alignment=motif_alignment,
        species=MOTIF_SPECIES,
        helper=MOTIF_SCRIPT,
        script="workflow/scripts/motifs/displayed_gaps.py"
    output:
        positions="results/gaps/{locus}/positions.tsv",
        summary="results/gaps/{locus}/summary.tsv"
    params:
        window_start=motif_setting("start"),
        window_end=motif_setting("end"),
        bounds=lambda wc: DISPLAY_START_END[wc.locus],
        taxa=motif_setting("species_count")
    wildcard_constraints:
        locus="RYR2-P|CAMK2D-E"
    shell:
        "python {input.script:q} {input.alignment:q} {input.species:q} {params.taxa} "
        "{params.window_start} {params.window_end} {params.bounds:q} {output.positions:q} {output.summary:q}"
