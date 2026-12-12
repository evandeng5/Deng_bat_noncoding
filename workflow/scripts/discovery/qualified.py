"""Assess phastCons elements against their full 21-species regional alignments."""
import argparse
import csv
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path


def acgt_counts(fasta):
    counts = {}
    name = None
    for line in fasta.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0].split(":")[0].split(".")[0]
            if name in counts:
                raise ValueError(f"Ambiguous duplicate aligned species {name}")
            counts[name] = 0
        elif line.strip():
            if name is None:
                raise ValueError("Unexpected FASTA format")
            counts[name] += sum(line.upper().count(base) for base in "ACGT")
    if not counts.get("Human"):
        raise ValueError("Regional FASTA lacks a callable human reference")
    return counts


def group_totals(counts, groups):
    reference = counts["Human"]
    return {group: sum(4 * reference <= 5 * counts.get(sp, 0) <= 6 * reference
                       for sp in species) for group, species in groups.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("maf", "candidates", "chrom", "species", "bed", "qc"):
        parser.add_argument("--" + key, required=True)
    args = parser.parse_args()
    groups = defaultdict(list)
    with open(args.species) as table:
        for row in csv.DictReader(table, delimiter="\t"):
            groups[row["group"]].append(row["species"])
    with tempfile.TemporaryDirectory() as temp, open(args.candidates) as source, \
            open(args.bed, "w") as passed, open(args.qc, "w") as report:
        region_maf = Path(temp) / "region.maf"
        report.write("chrom\tstart0\tend\thuman_ACGT\toutgroups\tyin\tyang\tpassed\n")
        for line in source:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            chrom, lo, hi = line.split()[:3]
            start, end = int(lo), int(hi)
            if chrom != args.chrom or start < 0 or start >= end:
                raise ValueError(f"Invalid phastCons interval: {line}")
            if end - start > 1000:
                continue
            region = f"Human.{chrom}:{start}-{end}"
            subprocess.run(["taffy", "view", "-i", args.maf, "-r", region, "-m",
                            "-o", str(region_maf)], check=True)
            fasta = subprocess.check_output(["msa_view", str(region_maf), "--missing-as-indels",
                                             "--out-format", "FASTA"], text=True)
            counts = acgt_counts(fasta)
            totals = group_totals(counts, groups)
            og, yin, yang = (totals[g] for g in ("outgroup", "yin", "yang"))
            ok = og >= 5 and yin >= 2 and yang >= 2 and yin + yang >= 10
            bed3 = f"{chrom}\t{start}\t{end}"
            report.write(f"{bed3}\t{counts['Human']}\t{og}\t{yin}\t{yang}\t{int(ok)}\n")
            if ok:
                passed.write(bed3 + "\n")


if __name__ == "__main__":
    main()
