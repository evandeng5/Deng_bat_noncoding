"""Reconcile every GFF feature to a tested BED and apply BH once per branch."""
import argparse
import math
import re
from pathlib import Path


def tested_coordinates(path, chrom):
    coords = []
    seen = set()
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            start, end = map(int, fields[1:3])
            key = (start, end)
            if fields[0] != chrom or start < 0 or not 20 <= end - start <= 1000:
                raise ValueError(f"{path}: invalid tested interval {line.strip()}")
            if key in seen:
                raise ValueError(f"{path}: duplicate interval {key}")
            seen.add(key)
            coords.append(key)
    return coords


def read_scores(path, chrom, coords):
    expected = set(coords)
    scores = {}
    with open(path) as handle:
        for line_no, line in enumerate(handle, start=1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"{path}:{line_no}: incomplete GFF record")
            key = (int(fields[3]) - 1, int(fields[4]))
            if fields[0] != chrom or key not in expected or key in scores:
                raise ValueError(f"{path}:{line_no}: unexpected or duplicate feature {key}")
            attributes = fields[8] if len(fields) > 8 else ""
            raw = re.search(r"(?:^|[;\s])pval=([^;\s]+)", attributes)
            if raw:
                p = float(raw[1])
            else:
                score = float(fields[5])
                if not math.isfinite(score) or score < 0:
                    raise ValueError(f"{path}:{line_no}: invalid ACC score")
                p = 10.0 ** -score
            if not math.isfinite(p) or not 0 <= p <= 1:
                raise ValueError(f"{path}:{line_no}: invalid P value")
            scores[key] = p
    if len(scores) != len(expected):
        raise ValueError(f"{path}: received {len(scores)} of {len(expected)} tested intervals")
    return scores


def adjust_bh(pvalues):
    count = len(pvalues)
    order = sorted(range(count), key=pvalues.__getitem__)
    adjusted = [0.0] * count
    ceiling = 1.0
    for rank in range(count, 0, -1):
        index = order[rank - 1]
        ceiling = min(ceiling, pvalues[index] * count / rank)
        adjusted[index] = ceiling
    return adjusted


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("chromosomes", "aliases", "beds"):
        parser.add_argument("--" + name, nargs="+", required=True)
    parser.add_argument("--gffs", nargs="+")
    parser.add_argument("--bars", type=Path)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--background", type=Path)
    args = parser.parse_args()
    if len(set(args.chromosomes)) != len(args.chromosomes) or len(set(args.aliases)) != len(args.aliases):
        parser.error("Chromosome IDs and aliases must be unique")
    if args.background:
        with args.background.open("w") as handle:
            for chrom, alias, bed in zip(args.chromosomes, args.aliases, args.beds, strict=True):
                for start, end in sorted(tested_coordinates(bed, chrom)):
                    handle.write(f"{alias}\t{start}\t{end}\n")
        return
    if not (args.bars and args.table and args.gffs):
        parser.error("Provide --background or all of --gffs, --bars and --table")
    intervals, pvalues = [], []
    for chrom, alias, bed, gff in zip(args.chromosomes, args.aliases, args.beds, args.gffs, strict=True):
        coords = tested_coordinates(bed, chrom)
        scores = read_scores(gff, chrom, coords)
        for start, end in sorted(coords):
            intervals.append((alias, start, end))
            pvalues.append(scores[(start, end)])
    if not intervals:
        raise ValueError("The genome-wide testing family is empty")
    with args.bars.open("w") as bars, args.table.open("w") as table:
        table.write("chrom\tstart0\tend\tp\tq\n")
        for interval, p, q in zip(intervals, pvalues, adjust_bh(pvalues)):
            bed3 = "\t".join(map(str, interval))
            table.write(f"{bed3}\t{p:.17g}\t{q:.17g}\n")
            if q < 0.05:
                bars.write(bed3 + "\n")


if __name__ == "__main__":
    main()
