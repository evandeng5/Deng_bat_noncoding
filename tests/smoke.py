"""Run a two-chromosome pooled-BH and SCREEN workflow in an isolated checkout."""
from pathlib import Path
import csv
import hashlib
import shutil
import subprocess
import tempfile
import yaml

ROOT = Path(__file__).resolve().parents[1]


def main():
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name in ("workflow", "config"):
            shutil.copytree(ROOT / name, work / name)
        shutil.copyfile(ROOT / "Snakefile", work / "Snakefile")
        discovery = {
            "chromosomes": {"A": "chr1", "B": "chrX"}, "branches": {"INT_01": "bat"},
            "tested_bed": "fixture/{chrom}.bed", "score_gff": "fixture/{branch}/{chrom}.gff",
        }
        data = work / "fixture"
        (data / "INT_01").mkdir(parents=True)
        (work / "config/discovery.yaml").write_text(yaml.safe_dump({"discovery": discovery}))
        for chrom, pvals in [("A", [0.0001, 0.9, 1]), ("B", [0.04, 0.0002, 1, 1])]:
            beds, gffs = [], []
            for index, p in enumerate(pvals):
                lo = 100 * index
                beds.append(f"{chrom}\t{lo}\t{lo + 25}\n")
                gffs.append(f"{chrom}\tphyloP\tregion\t{lo+1}\t{lo+25}\t.\t.\t.\tpval={p}\n")
            (data / f"{chrom}.bed").write_text("".join(beds))
            (data / "INT_01" / f"{chrom}.gff").write_text("".join(gffs))
        registry = data / "screen.bed"
        registry.write_bytes(b"chr1\t25\t50\tD1\tEH38E1\tdELS\n"
                             b"chrX\t124\t133\tD2\tEH38E2\tpELS\n"
                             b"chrX\t111\t113\tD3\tEH38E3\tdELS\n")
        ann_path = work / "config/annotation.yaml"
        cfg = yaml.safe_load(ann_path.read_text())
        cfg["annotation"].update(screen="fixture/screen.bed", screen_sha256=hashlib.sha256(registry.read_bytes()).hexdigest())
        ann_path.write_text(yaml.safe_dump(cfg))
        subprocess.run(["snakemake", "--cores", "1", "discovery", "ccre"], cwd=work, check=True)
        assert (work / "results/discovery/INT_01.bars.bed").read_text().splitlines() == [
            "chr1\t0\t25", "chrX\t100\t125"]
        with (work / "results/annotation/screen.tsv").open() as f:
            detail = list(csv.DictReader(f, delimiter="\t"))
        assert [r["overlap_bp"] for r in detail] == ["0", "1", "2"]
        counts = work / "results/annotation/screen_counts.tsv"
        assert counts.read_text().splitlines()[-1] == "2\t1"
        # The historical study files numbered the sex chromosomes 23 and 24.
        beds = work / "results/discovery/INT_01.bars.bed"
        beds.write_text(beds.read_text().replace("chrX", "chr23"))
        subprocess.run(["snakemake", "--cores", "1", "--forcerun", "ccre", "--", "ccre"], cwd=work, check=True)
        assert counts.read_text().splitlines()[-1] == "2\t1"


if __name__ == "__main__":
    main()
