"""Stage ERR13363410 reads and external reference assets for a local HiC-Pro run."""

import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def run_hicpro(inputs, outputs, executable, threads):
    # The executable may be an absolute path or the user's HiC-Pro on PATH.
    binary = shutil.which(str(executable))
    if not binary:
        raise FileNotFoundError("Install HiC-Pro 3.1.0 and set regulatory.hic_raw.executable")
    sample = "ERR13363410"
    for item in outputs:
        Path(item).parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hicpro-", dir=Path(outputs[0]).parent) as tmp:
        work = Path(tmp).resolve()
        reads = work / "reads" / sample
        reads.mkdir(parents=True)
        (reads / f"{sample}_R1.fastq.gz").symlink_to(Path(inputs.r1).resolve())
        (reads / f"{sample}_R2.fastq.gz").symlink_to(Path(inputs.r2).resolve())
        reference = work / "ref"
        reference.mkdir()
        for suffix, index in zip(("1", "2", "3", "4", "rev.1", "rev.2"), inputs.index):
            (reference / f"mMyoNat.{suffix}.bt2").symlink_to(Path(index).resolve())
        (reference / "chrom.sizes").symlink_to(Path(inputs.sizes).resolve())
        (reference / "fragments.bed").symlink_to(Path(inputs.fragments).resolve())
        config = Path(inputs.template).read_text().replace("@REFERENCE_DIR@", str(reference))
        (work / "config.txt").write_text(config.replace("@THREADS@", str(threads)))
        subprocess.run([binary, "-i", "reads", "-o", "run", "-c", "config.txt"], cwd=work, check=True)
        hic = work / "run" / "hic_results"
        matrix = hic / "matrix" / sample
        products = (hic / "data" / sample / f"{sample}.allValidPairs",
                    matrix / "iced" / "10000" / f"{sample}_10000_iced.matrix",
                    matrix / "raw" / "10000" / f"{sample}_10000_abs.bed")
        for product in products:
            if not product.is_file() or product.stat().st_size == 0:
                raise FileNotFoundError(f"Missing or empty HiC-Pro output: {product}")
        for product, destination in zip(products, outputs):
            os.replace(product, destination)


if __name__ == "__main__":
    run_hicpro(snakemake.input, snakemake.output, snakemake.params.executable, snakemake.threads)
