import math
import unittest
from unittest.mock import patch

from bioinformatics_toolkit.population import (dominant_probability, gene_orders,
                                                log_sequence_probabilities, rabbit_pairs)
from bioinformatics_toolkit.protein import (CODONS, nglycosylation_positions, open_reading_frames,
                                             protein_mass, splice_dna, splice_translate, translate)
from bioinformatics_toolkit.uniprot import fetch_protein, protein_motif_report


class ProteinTests(unittest.TestCase):
    def test_prot(self):
        self.assertEqual(len(CODONS), 64)
        self.assertEqual(translate("AUGGCUUAAUGG"), "MA")
        self.assertEqual(translate("AUGGC"), "M")

    def test_orf(self):
        self.assertIn("MM", open_reading_frames("ATGATGTAA"))
        self.assertIn("M", open_reading_frames("ATGATGTAA"))
        self.assertIn("M", open_reading_frames("TTACAT"))  # reverse strand
        self.assertEqual(open_reading_frames("ATGATG"), [])

    def test_prtm(self):
        self.assertAlmostEqual(protein_mass("AC"), 174.0463, places=4)

    def test_splc(self):
        self.assertEqual(splice_dna("ATGCCCGCTTAA", ["CCC"]), "ATGGCTTAA")
        self.assertEqual(splice_translate("ATGCCCGCTTAA", ["CCC"]), "MA")
        with self.assertRaises(ValueError):
            splice_dna("ATG", ["CCC"])

    def test_mprt(self):
        self.assertEqual(nglycosylation_positions("NNSTANPTA"), [1, 2])
        self.assertEqual(nglycosylation_positions("NPST"), [])
        report = protein_motif_report(["one", "two"], lambda s: {"one": "NAST", "two": "AAAA"}[s])
        self.assertEqual(report, {"one": [1]})

    def test_uniprot_http_mock(self):
        with patch("bioinformatics_toolkit.uniprot.urllib.request.urlopen") as mocked:
            mocked.return_value.__enter__.return_value.read.return_value = b">sp|P12345|TEST\nNAST\n"
            self.assertEqual(fetch_protein("P12345_TEST"), "NAST")
            request = mocked.call_args.args[0]
            self.assertEqual(request.full_url, "https://rest.uniprot.org/uniprotkb/P12345.fasta")
            self.assertEqual(mocked.call_args.kwargs["timeout"], 15.0)
        with self.assertRaises(ValueError):
            fetch_protein("https://untrusted.invalid")


class PopulationTests(unittest.TestCase):
    def test_fib(self):
        self.assertEqual(rabbit_pairs(5, 3), 19)
        self.assertEqual(rabbit_pairs(1, 5), 1)

    def test_iprb(self):
        self.assertAlmostEqual(dominant_probability(2, 2, 2), 0.7833333333)
        self.assertEqual(dominant_probability(2, 0, 0), 1)
        self.assertEqual(dominant_probability(0, 0, 2), 0)

    def test_perm(self):
        count, orders = gene_orders(3)
        solutions = list(orders)
        self.assertEqual(count, 6)
        self.assertEqual(len(solutions), 6)
        self.assertEqual(solutions[0], (1, 2, 3))

    def test_prob(self):
        self.assertAlmostEqual(log_sequence_probabilities("ATGC", [.5])[0], math.log10(.25**4))
        self.assertEqual(log_sequence_probabilities("A", [1.0]), [float("-inf")])
        self.assertEqual(log_sequence_probabilities("G", [1.0]), [math.log10(.5)])
        with self.assertRaises(ValueError):
            log_sequence_probabilities("A", [1.01])
