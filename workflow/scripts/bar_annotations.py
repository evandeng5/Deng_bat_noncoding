"""Combine tested intervals, GREAT assignments and SCREEN v3 hits for Table S4."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

ORDER = {f"chr{label}": i for i, label in enumerate([*range(1, 23), "X", "Y"])}


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def key(row):
    return row["chrom"], int(row["start0"]), int(row["end"])


def assemble(screen, associations, output):
    bars = defaultdict(list)
    for row in rows(screen):
        hits = bars[key(row)]
        if row["accession"] != ".":
            hits.append((row["accession"], row["class"]))
    great = {}
    for row in rows(associations):
        k = key(row)
        if k in great or k not in bars:
            raise ValueError(f"Duplicate or unrecognized GREAT interval {k}")
        genes, distances = row["genes"], row["signed_distance_bp"]
        pairs = zip(genes.split(";"), distances.split(";"), strict=True)
        valid = [(gene, int(d)) for gene, d in pairs if gene not in ("", ".", "NA") and d not in ("", ".", "NA")]
        primary = min(valid, key=lambda x: abs(x[1]), default=(".", "."))
        great[k] = (*primary, genes, distances)
    with output.open("w", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["bar_id", "chrom", "tested_start_1based", "tested_end_1based",
                      "representative_gene", "signed_distance_bp", "all_genes", "all_signed_distances_bp",
                      "ccre_accessions", "ccre_classes"])
        for rank, k in enumerate(sorted(bars, key=lambda k: (ORDER[k[0]], k[1], k[2])), 1):
            chrom, lo, hi = k
            hits = bars[k]
            out.writerow([f"BAR{rank:03d}.{chrom}", chrom, lo + 1, hi, *great.get(k, (".",) * 4),
                          ";".join(a for a, _ in hits) or ".", ";".join(c for _, c in hits) or "."])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("screen", "associations", "output"):
        p.add_argument(name, type=Path)
    assemble(**vars(p.parse_args()))
