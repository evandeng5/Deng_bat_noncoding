"""Recalculate the balanced, nested reporter comparisons from Prism run means."""

import csv
import io
import json
import math
import statistics
import zipfile


# Each key identifies the aggregate three-experiment Prism analysis. The project
# also contains alternative/single-experiment analyses with similar sheet names.
ANALYSES = {
    ("RYR2-P", "PEAKrapid"): "038C53D2-2093-43F4-9536-99341A8FB2FB",
    ("RYR2-P", "PaKiT"): "46D3E57F-E79D-4FEC-95F2-0B067F367486",
    ("CAMK2D-E", "PEAKrapid"): "FEEFF550-8C76-4E57-9F2C-9D568618CCEB",
    ("CAMK2D-E", "PaKiT"): "72F4DDAB-F147-466E-BBD0-06125DD266CA",
}


def balanced_test(groups):
    """Two clades, two/three species per clade, three run means per species."""
    clade_means = [statistics.mean(statistics.mean(s) for s in clade) for clade in groups]
    within_ss = sum(sum((x - statistics.mean(s)) ** 2 for x in s)
                    for clade in groups for s in clade)
    between_ss = sum(3 * (statistics.mean(s) - mean) ** 2
                     for clade, mean in zip(groups, clade_means) for s in clade)
    # REML for a balanced random intercept (species nested in clade). Pool the
    # residuals over 15-2 df at the zero between-species variance boundary.
    within_ms, between_ms = within_ss / 10, between_ss / 3
    if between_ms < within_ms:
        residual = (within_ss + between_ss) / 13
        variance_of_species_mean = residual / 3
    else:
        variance_of_species_mean = between_ms / 3
    se = math.sqrt(variance_of_species_mean * (1 / 2 + 1 / 3))
    if se == 0:
        raise ValueError("Reporter comparison has zero standard error")
    t = abs(clade_means[0] - clade_means[1]) / se
    # Two-sided Student t with 5 species - 2 groups = 3 denominator df.
    u = t / math.sqrt(3)
    p = (2 / math.pi) * (math.atan2(1.0, u) - u / (1 + u * u))
    return t, p


def recompute(project, output):
    with zipfile.ZipFile(project) as archive, open(output, "w", newline="") as stream:
        def read_json(member):
            return json.loads(archive.read(member))

        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["locus", "cell_line", "n_nonbat_species", "n_bat_species",
                         "experiments_per_construct", "df", "abs_t", "p_two_sided", "prism_p"])
        for (locus, cell), uid in ANALYSES.items():
            base = f"analyses/{uid}/"
            analysis = read_json(base + "sheet.json")
            labels = [dataset["title"] for dataset in analysis["inputDataSets"]]
            if analysis["analysisClass"] != "NESTED_T_TEST" or labels != ["non-bats", "bats"]:
                raise ValueError(f"Unexpected nested design in {uid}")
            sheet = analysis["inputSheets"][0]["uid"]
            table = read_json(f"data/sheets/{sheet}/sheet.json")["table"]
            raw = archive.read(f"data/tables/{table['uid']}/data.csv").decode("utf-8-sig")
            rows = list(csv.reader(io.StringIO(raw)))
            if len(rows) != 3 or any(len(row) != 6 or row[2].strip() for row in rows):
                raise ValueError(f"Expected three experiments with two non-bat and three bat species in {uid}")
            columns = [[float(row[i]) for row in rows] for i in (0, 1, 3, 4, 5)]
            if not all(math.isfinite(x) for column in columns for x in column):
                raise ValueError(f"Non-finite reporter run mean in {uid}")
            t, p = balanced_test([columns[:2], columns[2:]])
            model = read_json(base + "results.json")["content"]["tTestModel"]
            stats = model["fixedEffects"]["colFactor"]["tTest"]
            archived_p = stats["pValue"]["value"]
            if stats["df"] != 3 or not math.isclose(p, archived_p, abs_tol=1e-8, rel_tol=1e-7):
                raise ValueError(f"Recalculation disagrees with the archived nested test for {locus} {cell}")
            writer.writerow([locus, cell, 2, 3, 3, 3, t, p, archived_p])


if __name__ == "__main__":
    recompute(snakemake.input[0], snakemake.output[0])
