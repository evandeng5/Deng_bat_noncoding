"""Check each curated occurrence against a complete projected FIMO hit table."""
import argparse
import csv
from pathlib import Path


def key(row):
    return (row["motif_id"], row["species"], int(row["degapped_start"]),
            int(row["degapped_end"]), int(row["msa_start"]), int(row["msa_end"]),
            row["strand"], float(row["score"]), float(row["pvalue"]), row["matched_seq"])


def verify(mapped, curated):
    with curated.open() as handle:
        expected = {key(row) for row in csv.DictReader(handle, delimiter="\t")}
    if not expected:
        raise ValueError("Curated table is empty")
    found = set()
    total = 0
    with mapped.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            total += 1
            record = key(row)
            if record in expected:
                found.add(record)
    print(f"{len(found)}/{len(expected)} curated occurrences recovered among {total} FIMO hits")
    if found != expected:
        raise ValueError(f"Missing example: {next(iter(expected - found))}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mapped", type=Path)
    parser.add_argument("curated", type=Path)
    args = parser.parse_args()
    verify(args.mapped, args.curated)
