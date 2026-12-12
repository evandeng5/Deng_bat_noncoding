"""Test whether a single called domain contains the whole focal BAR and gene."""

import csv


def check_domains(domain_file, loci, output):
    domains = {}
    with open(domain_file) as stream:
        for line_no, line in enumerate(stream, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            chrom, start, end, *_ = line.rstrip().split("\t")
            start, end = int(start), int(end)
            if start < 0 or end <= start:
                raise ValueError(f"Invalid domain at line {line_no}")
            domains.setdefault(chrom, []).append((start, end))
    with open(output, "w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["locus", "chrom", "bar_start0", "bar_end0", "gene_start0",
                         "gene_end0", "shared_domain", "shared_domain_intervals_bed0"])
        for gene, locus in loci.items():
            chrom = locus["contig"]
            bar_start, bar_end = locus["bar"]
            gff_start, gene_end = locus["gene"]
            gene_start = gff_start - 1
            if chrom not in domains:
                raise ValueError(f"No domains for {chrom}; verify the assembly and contig names")
            if not (0 <= gene_start < gene_end and 0 <= bar_start < bar_end):
                raise ValueError(f"Invalid coordinates for {gene}")
            shared = sorted((a, b) for a, b in domains[chrom]
                            if a <= min(bar_start, gene_start) and b >= max(bar_end, gene_end))
            writer.writerow([gene, chrom, bar_start, bar_end, gene_start, gene_end,
                             int(bool(shared)), ",".join(f"{a}-{b}" for a, b in shared) or "."])


if __name__ == "__main__":
    check_domains(snakemake.input[0], snakemake.params.loci, snakemake.output[0])
