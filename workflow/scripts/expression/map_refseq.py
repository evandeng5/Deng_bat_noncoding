"""Build the transcript-to-symbol mapping used by the six-species panel."""
import argparse
import csv
import gzip
from pathlib import Path


# These three aliases were checked by the archived v14 import script.
DESCRIPTION_ALIASES = {
    "RYR2": ("ryanodine receptor 2",),
    "CAMK2D": ("calcium/calmodulin dependent protein kinase ii delta",
               "calcium/calmodulin-dependent protein kinase ii delta"),
    "ANK2": ("ankyrin 2", "ankyrin-2"),
}


def gene_symbol(attributes):
    name = (attributes.get("gene_name") or attributes.get("gene") or
            attributes.get("Name", "")).upper()
    description = attributes.get("description", "").lower()
    if name not in DESCRIPTION_ALIASES and "like" not in description and "pseudo" not in description:
        for symbol, aliases in DESCRIPTION_ALIASES.items():
            if description.startswith(aliases):
                return symbol
    return name


def build_map(source, output):
    opener = gzip.open if source.suffix == ".gz" else open
    genes = {}
    transcripts = []
    with opener(source, "rt", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Expected 9 GFF3 columns on line {line_number}")
            feature = fields[2]
            if feature not in {"gene", "mRNA", "transcript"}:
                continue
            attrs = dict(entry.split("=", 1) for entry in fields[8].split(";") if "=" in entry)
            if feature == "gene":
                gid = attrs.get("ID") or attrs.get("gene_id")
                symbol = gene_symbol(attrs)
                if gid and symbol:
                    genes[gid] = symbol
            else:
                tid = attrs.get("ID") or attrs.get("transcript_id")
                parent = attrs.get("Parent", "").split(",")[0]
                if tid and parent:
                    transcripts.append((tid, parent))

    mapping = {}
    for tid, parent in transcripts:
        if parent not in genes:
            continue
        symbol = genes[parent]
        if tid in mapping and mapping[tid] != symbol:
            raise ValueError(f"Transcript {tid} has conflicting gene symbols")
        mapping[tid] = symbol
    if not mapping:
        raise ValueError(f"No mRNA/transcript IDs had a parent gene with a symbol in {source}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["transcript_id", "gene_symbol"])
        writer.writerows(mapping.items())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gff", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build_map(args.gff, args.output)
