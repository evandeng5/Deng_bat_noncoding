"""Summarize the displayed sampling windows in the orientation of the human locus."""

import csv
import math

import pyBigWig


def summarize(bigwig, intervals, sample, unit, output):
    with pyBigWig.open(str(bigwig)) as track, open(output, "w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "locus", "contig", "strand", "start0", "end0",
                         "insert_start0", "insert_end0", "unit", "mean_signal", "has_data"])
        for name, (chrom, start, end, strand) in intervals.items():
            if strand not in ("+", "-") or start < 0 or end <= start:
                raise ValueError(f"Invalid fragment for {sample} {name}")
            center = 100 * round((start + end) / 200)
            left, right = center - 4000, center + 4000
            if chrom not in track.chroms() or left < 0 or right > track.chroms(chrom):
                raise ValueError(f"Unknown chromosome or window outside track: {chrom}:{left}-{right}")
            values = track.stats(chrom, left, right, nBins=32, type="mean", exact=True)
            order = range(32) if strand == "+" else reversed(range(32))
            for i in order:
                value = values[i]
                observed = value is not None and math.isfinite(value)
                bin_start = left + 250 * i
                writer.writerow([sample, name, chrom, strand, bin_start, bin_start + 250,
                                 start, end, unit, value if observed else 0, int(observed)])


if __name__ == "__main__":
    summarize(snakemake.input.bw, snakemake.params.intervals, snakemake.wildcards.run,
              snakemake.params.unit, snakemake.output[0])
