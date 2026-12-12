"""Intersect zero-based hg38 BED coordinates with the six-column SCREEN v3 registry."""
import argparse
import csv
import gzip
import hashlib
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path


def intervals(path, min_columns):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < min_columns:
                raise ValueError(f"{path}:{line_no}: expected at least {min_columns} BED fields")
            chrom = {"chr23": "chrX", "chr24": "chrY"}.get(fields[0], fields[0])
            start, end = map(int, fields[1:3])
            if not chrom.startswith("chr") or start < 0 or end <= start:
                raise ValueError(f"{path}:{line_no}: invalid UCSC BED interval")
            yield chrom, start, end, fields[3:]


def intersect(bars, registry, detail, summary, sha256=None):
    if sha256:
        opener = gzip.open if registry.suffix == ".gz" else open
        with opener(registry, "rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        if digest != sha256:
            raise ValueError(f"Registry SHA-256 mismatch: {digest}. Check the SCREEN release.")
    hits = {}
    grouped = defaultdict(list)
    for chrom, start, end, _ in intervals(bars, 3):
        key = (chrom, start, end)
        if key in hits:
            raise ValueError(f"Duplicate BAR: {key}")
        hits[key] = set()
        grouped[chrom].append((start, end))
    index = {}
    for chrom, spans in grouped.items():
        spans.sort()
        max_ends = []
        for _, end in spans:
            max_ends.append(max(end, max_ends[-1] if max_ends else 0))
        index[chrom] = (max_ends, spans)
    for chrom, start, end, extra in intervals(registry, 6):
        accession, category = extra[1:3]
        if not accession.startswith("EH38E"):
            raise ValueError("Expected the SCREEN v3 element accession in BED column five")
        if chrom not in index:
            continue
        max_ends, spans = index[chrom]
        i = bisect_right(max_ends, start)
        while i < len(spans) and spans[i][0] < end:
            lo, hi = spans[i]
            if hi > start:
                hits[(chrom, lo, hi)].add((accession, category, min(hi, end) - max(lo, start)))
            i += 1
    with detail.open("w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(("chrom", "start0", "end", "accession", "class", "overlap_bp"))
        for key, annotations in hits.items():
            for match in sorted(annotations) or [(".", ".", 0)]:
                out.writerow((*key, *match))
    summary.write_text(f"total_bars\tbars_with_ccre\n{len(hits)}\t{sum(map(bool, hits.values()))}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("bars", "registry", "detail", "summary"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--sha256", help="SHA-256 of the uncompressed SCREEN BED")
    args = parser.parse_args()
    intersect(**vars(args))
