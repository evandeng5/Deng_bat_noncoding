"""Count forward-reference positions opposite a gap in every represented bat."""
import argparse
import csv
from pathlib import Path

from windows import read_alignment


def count(args):
    rows = read_alignment(args.alignment)
    with args.species.open() as handle:
        groups = {label: group for group, label in csv.reader(handle, delimiter="\t")}
    if set(rows) - groups.keys() or len(rows) != args.taxa:
        raise ValueError("Unexpected taxon labels or coverage")
    outgroups = [seq for name, seq in rows.items() if groups[name] == "outgroup"]
    bats = [seq for name, seq in rows.items() if groups[name] != "outgroup"]
    human = rows["Human"]
    if len(outgroups) != 6 or not bats or len(human.replace("-", "")) != args.window_end - args.window_start + 1:
        raise ValueError("Check the alignment, species and human reference span")
    if not args.window_start <= args.start <= args.end <= args.window_end:
        raise ValueError("Displayed interval outside the supplied alignment")
    pos = args.window_start - 1
    retained = []
    with args.positions.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["position_1based", "msa_column_1based", "outgroups_with_base", "outgroups_total", "bats_with_gap"])
        for i, base in enumerate(human):
            if base == "-":
                continue
            pos += 1
            if args.start <= pos <= args.end and base in "ACGT" and all(bat[i] == "-" for bat in bats):
                n = sum(outgroup[i] in "ACGT" for outgroup in outgroups)
                retained.append(n)
                writer.writerow([pos, i + 1, n, len(outgroups), len(bats)])
    args.summary.write_text("bat_shared_gap_bp\tall_outgroups_retain_base_bp\n"
                            f"{len(retained)}\t{retained.count(len(outgroups))}\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["alignment", "species"]:
        p.add_argument(key, type=Path)
    for key in ["taxa", "window_start", "window_end", "start", "end"]:
        p.add_argument(key, type=int)
    for key in ["positions", "summary"]:
        p.add_argument(key, type=Path)
    count(p.parse_args())
