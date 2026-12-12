"""Numerical and interval edge cases from the manuscript-level audit."""

import csv
import importlib.util
from pathlib import Path
import tempfile
import unittest


SCRIPTS = Path(__file__).resolve().parents[2] / "workflow" / "scripts" / "regulatory"


def load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class RegulatoryTests(unittest.TestCase):
    def test_reml_zero_variance_boundary(self):
        # Equal species means within clades, nonzero run variance. Prism pools
        # within- and between-species sums of squares with a zero random effect.
        groups = [[[2, 3, 4], [2, 3, 4]], [[0, 1, 2], [0, 1, 2], [0, 1, 2]]]
        t, p = load("reporter_tests").balanced_test(groups)
        self.assertAlmostEqual(t, (4 / ((10 / 13) * (1 / 6 + 1 / 9))) ** 0.5)
        self.assertGreater(p, 0)
        self.assertLess(p, 0.05)

    def test_shared_domain_requires_entire_gene_and_fragment(self):
        with tempfile.TemporaryDirectory() as tmp:
            bed, out = Path(tmp) / "domains.bed", Path(tmp) / "report.tsv"
            bed.write_text("ctg\t10\t20\nctg\t20\t30\n")
            loci = {"inside": {"bar": [10, 12], "gene": [11, 20], "contig": "ctg"},
                    "crossing": {"bar": [10, 12], "gene": [20, 21], "contig": "ctg"}}
            load("domain_membership").check_domains(bed, loci, out)
            with out.open() as stream:
                rows = list(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual([r["shared_domain"] for r in rows], ["1", "0"])
            self.assertEqual(rows[0]["gene_start0"], "10")


if __name__ == "__main__":
    unittest.main()
