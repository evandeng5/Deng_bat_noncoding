"""Trim a paired/single library and retain its Salmon estimate and QC records."""

import os
from pathlib import Path
import subprocess
import tempfile


def quantify(raw_files, index_dir, output, threads, log_file):
    quant = Path(output.quant)
    quant.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="salmon-", dir=quant.parent) as folder:
        work = Path(folder)
        clean1, clean2 = work / "read1.fq.gz", work / "read2.fq.gz"
        paired = len(raw_files) == 2
        trim = ["fastp", "-w", str(threads), "-l", "60" if paired else "25",
                "-i", raw_files[0], "-o", clean1,
                "--json", work / "fastp.json", "--html", work / "fastp.html"]
        quant_cmd = ["salmon", "quant", "-i", index_dir, "-l", "A", "--validateMappings",
                     "-p", str(threads), "-o", work / "quant"]
        if paired:
            trim.extend(["-I", raw_files[1], "-O", clean2])
            quant_cmd.extend(["-1", clean1, "-2", clean2])
        else:
            quant_cmd.extend(["-r", clean1])
        with open(log_file, "w") as log:
            for command in (trim, quant_cmd):
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        products = [(work / "quant" / "quant.sf", output.quant),
                    (work / "quant" / "aux_info" / "meta_info.json", output.meta),
                    (work / "quant" / "cmd_info.json", output.command),
                    (work / "fastp.json", output.qc_json), (work / "fastp.html", output.qc_html)]
        for src, dest in products:
            if not src.is_file() or not src.stat().st_size:
                raise ValueError(f"Missing or empty output {src.name}")
            Path(dest).parent.mkdir(parents=True, exist_ok=True)
            os.replace(src, dest)


if __name__ == "__main__":
    quantify(snakemake.input.fastqs, snakemake.params.index_dir, snakemake.output,
             snakemake.threads, snakemake.log[0])
