import csv
from functools import lru_cache
from pathlib import Path

READ_SETTINGS = config.get("reads", {})
READ_MANIFEST = READ_SETTINGS.get("samples", "config/reads_samples.tsv")
READ_INDEX = READ_SETTINGS.get("index_pattern", "data/expression/index/{species}")
READ_OUT = "results/expression/from_reads/{species}/{sample}"


@lru_cache(maxsize=1)
def read_libraries():
    samples = {}
    with open(READ_MANIFEST, newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample = row["sample"]
            if not sample or sample in samples:
                raise ValueError(f"Duplicate or empty sample in {READ_MANIFEST}: {sample!r}")
            if row["layout"] not in ("SINGLE", "PAIRED") or not row["r1"] or row["r1"] == "-":
                raise ValueError(f"Invalid layout or read 1 for {sample}")
            has_r2 = row["r2"] not in ("", "-")
            if has_r2 != (row["layout"] == "PAIRED") or row["r1"] == row["r2"]:
                raise ValueError(f"Read paths disagree with layout for {sample}")
            samples[sample] = row
    if not samples:
        raise ValueError(f"No libraries in {READ_MANIFEST}")
    return samples


def read_fastqs(wc):
    row = read_libraries().get(wc.sample)
    if row is None or row["species"] != wc.species:
        raise ValueError(f"Unknown species/sample pair: {wc.species}/{wc.sample}")
    return [row["r1"], row["r2"]] if row["layout"] == "PAIRED" else [row["r1"]]


def read_index_files(wc):
    directory = Path(READ_INDEX.format(species=wc.species))
    marker = directory / "versionInfo.json"
    # Track index updates even when an existing file changes in place.
    return [str(marker)] + sorted(str(p) for p in directory.glob("*") if p.is_file() and p != marker)


rule reads:
    input:
        lambda wc: [READ_OUT.format(**row) + "/quant.sf" for row in read_libraries().values()]


rule reads_salmon:
    input:
        fastqs=read_fastqs,
        index_files=read_index_files,
        manifest=READ_MANIFEST,
    output:
        quant=READ_OUT + "/quant.sf",
        meta=READ_OUT + "/aux_info/meta_info.json",
        command=READ_OUT + "/cmd_info.json",
        qc_json=READ_OUT + "/fastp.json",
        qc_html=READ_OUT + "/fastp.html",
    params: index_dir=lambda wc: READ_INDEX.format(species=wc.species)
    log: READ_OUT + "/preprocessing.log"
    threads: 8
    conda: "../envs/reads.yaml"
    script: "../scripts/reads/quantify.py"
