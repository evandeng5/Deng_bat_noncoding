"""Build the historical human RefSeq exon mask in BED coordinates."""
import argparse
import gzip
from collections import defaultdict


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gff")
    parser.add_argument("bed")
    parser.add_argument("chromosomes", nargs="+")
    args = parser.parse_args()
    chromosomes = set(args.chromosomes)
    spans = defaultdict(set)
    opener = gzip.open if args.gff.endswith(".gz") else open
    with opener(args.gff, "rt") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] in chromosomes and fields[2] == "exon" and fields[1] != "Curated Genomic":
                start, end = int(fields[3]) - 1, int(fields[4])
                if start < 0 or end <= start:
                    raise ValueError(f"Invalid exon interval: {line}")
                spans[fields[0]].add((start, end))
    with open(args.bed, "w") as output:
        for chrom in args.chromosomes:
            if not spans[chrom]:
                raise ValueError(f"No retained exons on {chrom}; verify RefSeq accessions and release")
            merged = []
            for start, end in sorted(spans[chrom]):
                if merged and start <= merged[-1][1]:
                    merged[-1][1] = max(end, merged[-1][1])
                else:
                    merged.append([start, end])
            for start, end in merged:
                output.write(f"{chrom}\t{start}\t{end}\n")


if __name__ == "__main__":
    main()
