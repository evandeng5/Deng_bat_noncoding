"""Small regressions for coordinate, family, length and mask handling."""
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SRC = Path(__file__).resolve().parents[2] / "workflow" / "scripts" / "discovery"


def module(name):
    spec = importlib.util.spec_from_file_location(name, SRC / (name + ".py"))
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


class DiscoveryTests(unittest.TestCase):
    def test_global_family_and_strict_boundary(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            for chrom, rows in (("A", [(1, 20, ".025"), (101, 120, ".5")]),
                               ("B", [(11, 30, ".001"), (81, 100, ".3")])):
                with (work / (chrom + ".bed")).open("w") as bed, (work / (chrom + ".gff")).open("w") as gff:
                    gff.write("##gff-version 3\n")
                    for start1, end, p in rows:
                        bed.write(f"{chrom}\t{start1-1}\t{end}\n")
                        gff.write(f"{chrom}\tphyloP\tCNE\t{start1}\t{end}\t1\t.\t.\tpval={p}\n")
            cmd = [sys.executable, str(SRC / "aggregate.py"), "--chromosomes", "A", "B",
                   "--aliases", "chr1", "chrX", "--beds", "A.bed", "B.bed", "--gffs",
                   "A.gff", "B.gff", "--bars", "bars.bed", "--table", "all.tsv"]
            subprocess.run(cmd, cwd=work, check=True)
            self.assertEqual((work / "bars.bed").read_text(), "chrX\t10\t30\n")
            (work / "B.gff").write_text("")
            self.assertNotEqual(subprocess.run(cmd, cwd=work, capture_output=True).returncode, 0)

    def test_score_only_and_duplicate(self):
        with tempfile.TemporaryDirectory() as tmp:
            gff = Path(tmp) / "scores.gff"
            record = "chr1\tphyloP\tCNE\t1\t20\t2\t.\t.\t.\n"
            gff.write_text(record)
            read = module("aggregate").read_scores
            self.assertAlmostEqual(read(gff, "chr1", [(0,20)])[(0,20)], 0.01)
            gff.write_text(record * 2)
            with self.assertRaisesRegex(ValueError, "duplicate"):
                read(gff, "chr1", [(0,20)])

    def test_exon_sources_and_boundaries(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work / "test.gff").write_text(
                "c\tRefSeq\texon\t10\t20\t.\t+\t.\t.\n"
                "c\tRefSeq\texon\t21\t22\t.\t+\t.\t.\n"
                "c\tCurated Genomic\texon\t23\t40\t.\t+\t.\t.\n"
                "c\tRefSeq\tCDS\t41\t55\t.\t+\t.\t.\n")
            subprocess.run([sys.executable, str(SRC / "prepare_exons.py"), "test.gff", "mask.bed", "c"],
                           cwd=work, check=True)
            self.assertEqual((work / "mask.bed").read_text(), "c\t9\t22\n")

    def test_insertions_and_missing_species(self):
        qc = module("qualified")
        counts = qc.acgt_counts(">Human.c\nAAAAA--N\n>bat.c\nAAAACG-N\n>rodent.c\nAAA---N-\n")
        self.assertEqual(qc.group_totals(counts, {"og": ["Human", "rodent"], "bats": ["bat", "absent"]}),
                         {"og": 1, "bats": 1})


if __name__ == "__main__":
    unittest.main()
