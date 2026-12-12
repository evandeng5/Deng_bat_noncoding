"""Extract human-anchored MAF windows and project both-strand FIMO hits to MSA columns."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path


H14CORE_SHA256 = "852c05f10240c510ed49a31fef643e7aeed20b672861fb253ab1815cc2fb0326"


def read_species(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {row["species"]: row["group"] for row in rows}


def maf_blocks(handle):
    block = []
    for line in handle:
        fields = line.split()
        if not fields or fields[0] == "a":
            if block:
                yield block
                block = []
        elif fields[0] == "s":
            if len(fields) != 7:
                raise ValueError("Expected an s line with seven fields")
            block.append(fields[1:])
    if block:
        yield block


def extract(maf, species_path, reference, start, end, output):
    species = read_species(species_path)
    start0 = start - 1  # manuscript reference window is 1-based, closed
    if start0 < 0 or end <= start0:
        raise ValueError("Invalid 1-based inclusive reference window")
    slices = []
    opener = gzip.open if maf.suffix == ".gz" else open
    with opener(maf, "rt") as handle:
        for block in maf_blocks(handle):
            refs = [row for row in block if row[0] == reference]
            if not refs:
                continue
            if len(refs) != 1 or refs[0][3] != "+":
                raise ValueError("Expected one human plus-strand reference row per block")
            _, offset, size, _, _, text = refs[0]
            offset, size = int(offset), int(size)
            left, right = max(start0, offset), min(end, offset + size)
            if left >= right:
                continue
            human_cols = [i for i, base in enumerate(text) if base != "-"]
            if len(human_cols) != size:
                raise ValueError("MAF reference size does not match its sequence")
            first, last = human_cols[left-offset], human_cols[right-offset-1] + 1
            part = {}
            for src, _, _, _, _, seq in block:
                sp = src.split(".", 1)[0]
                if sp not in species:
                    continue
                if sp in part or len(seq) != len(text):
                    raise ValueError(f"Duplicate or unequal alignment row for {sp} at {left}")
                part[sp] = seq[first:last].upper()
            slices.append((left, right, last - first, part))

    # Reject overlapping or incomplete reference coverage rather than duplicating/skipping bases.
    cursor = start0
    assembled = {sp: [] for sp in species}
    for left, right, width, part in sorted(slices, key=lambda s: s[0]):
        if left != cursor:
            raise ValueError(f"Gap or overlap between reference slices at {cursor}")
        for sp in species:
            assembled[sp].append(part.get(sp, "-" * width))
        cursor = right
    if cursor != end:
        raise ValueError(f"Incomplete MAF coverage of {reference}:{start}-{end}")
    with output.open("w") as handle:
        for sp, parts in assembled.items():
            seq = "".join(parts)
            if seq.strip("-N"):
                handle.write(f">{sp}\n{seq}\n")


def read_alignment(path):
    rows = {}
    current = None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                if current in rows:
                    raise ValueError(f"Duplicate sequence {current}")
                rows[current] = []
            elif current is None:
                raise ValueError("Sequence precedes FASTA header")
            else:
                rows[current].append(line.upper())
    result = {sp: "".join(parts) for sp, parts in rows.items()}
    if len({len(seq) for seq in result.values()}) != 1:
        raise ValueError("Expected aligned FASTA rows of equal length")
    return result


def prepare(alignment, species_path, count, width, fasta, columns):
    rows = read_alignment(alignment)
    groups = read_species(species_path)
    if set(rows) - groups.keys() or len(rows) != count:
        raise ValueError(f"Expected {count} study taxa in aligned FASTA")
    if sum(groups[sp] == "outgroup" for sp in rows) != 6:
        raise ValueError("Expected all six outgroups in the alignment")
    if "Human" not in rows or len(rows["Human"].replace("-", "")) != width:
        raise ValueError(f"Expected {width} human bases in the window")
    with fasta.open("w") as out, columns.open("w", newline="") as coords:
        writer = csv.writer(coords, delimiter="\t", lineterminator="\n")
        writer.writerow(["species", "sequence_position", "msa_column"])
        for sp, seq in rows.items():
            kept = [(idx, base) for idx, base in enumerate(seq, 1) if base not in "-N"]
            if not kept:
                raise ValueError(f"No scannable sequence for {sp}")
            out.write(f">{sp}\n{''.join(base for idx, base in kept)}\n")
            writer.writerows((sp, i, idx) for i, (idx, base) in enumerate(kept, 1))


def check_db(path):
    digest = hashlib.sha256()
    motifs = 0
    with path.open("rb") as handle:
        for line in handle:
            digest.update(line)
            motifs += line.startswith(b"MOTIF ")
    if motifs != 1595 or digest.hexdigest() != H14CORE_SHA256:
        raise ValueError("Expected the 1,595-matrix H14CORE v14 MEME file; see docs/motifs.md")


def remap(hits, columns, output):
    positions = {}
    with columns.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            positions[(row["species"], int(row["sequence_position"]))] = row["msa_column"]
    with hits.open() as handle, output.open("w", newline="") as out:
        rows = csv.DictReader((line for line in handle if line.strip() and not line.startswith("#")), delimiter="\t")
        required = {"motif_id", "sequence_name", "start", "stop", "strand", "score", "p-value", "matched_sequence"}
        if not required.issubset(rows.fieldnames or []):
            raise ValueError("Expected FIMO --text tabular output")
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["motif_id", "species", "degapped_start", "degapped_end",
                         "msa_start", "msa_end", "strand", "score", "pvalue", "matched_seq"])
        for row in rows:
            sp = row["sequence_name"]
            start, end = int(row["start"]), int(row["stop"])
            writer.writerow([row["motif_id"], sp, start, end, positions[sp, start],
                             positions[sp, end], row["strand"], row["score"], row["p-value"],
                             row["matched_sequence"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name, function, fields in [
        ("extract", extract, [("maf", Path), ("species_path", Path), ("reference", str), ("start", int), ("end", int), ("output", Path)]),
        ("prepare", prepare, [("alignment", Path), ("species_path", Path), ("count", int), ("width", int), ("fasta", Path), ("columns", Path)]),
        ("check-db", check_db, [("path", Path)]),
        ("remap", remap, [("hits", Path), ("columns", Path), ("output", Path)]),
    ]:
        command = sub.add_parser(name)
        command.set_defaults(run=function)
        for field, field_type in fields:
            command.add_argument(field, type=field_type)
    kwargs = vars(parser.parse_args())
    kwargs.pop("command")
    kwargs.pop("run")(**kwargs)
