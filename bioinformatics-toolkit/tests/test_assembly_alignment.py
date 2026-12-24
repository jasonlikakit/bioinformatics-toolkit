import random
import unittest

from bioinformatics_toolkit.alignment import BLOSUM62, edit_distance, global_alignment, global_alignment_score
from bioinformatics_toolkit.assembly import assemble_reads, correct_reads, overlap_graph, overlap_length
from bioinformatics_toolkit.fasta import FastaRecord


class AssemblyTests(unittest.TestCase):
    def test_grph(self):
        records = [FastaRecord("a", "AAATTT"), FastaRecord("b", "TTTCCC"),
                   FastaRecord("c", "CCCAAA")]
        self.assertEqual(overlap_graph(records), [("a", "b"), ("b", "c"), ("c", "a")])

    def test_corr(self):
        self.assertEqual(correct_reads(["AAAA", "TTTT", "AAAT"]), [("AAAT", "AAAA")])
        self.assertEqual(correct_reads(["ATAT", "ATAT"]), [])
        with self.assertRaises(ValueError):
            correct_reads(["AAAA", "CCCA"])

    def test_long(self):
        reads = ["AGACCTGCCG", "ATTAGACCTG", "GCCGGAATAC", "CCTGCCGGAA"]
        self.assertEqual(assemble_reads(reads), "ATTAGACCTGCCGGAATAC")
        self.assertEqual(assemble_reads(["ACGT", "CG", "ACGT"]), "ACGT")
        with self.assertRaises(ValueError):
            assemble_reads(["AAAA", "CCCC"])

    def test_overlap_length(self):
        self.assertEqual(overlap_length("AACCG", "CCGTT"), 3)
        self.assertEqual(overlap_length("AAAA", "AA"), 2)
        self.assertEqual(overlap_length("AAA", "CCC"), 0)

    def test_overlap_against_brute_force(self):
        rng = random.Random(17)
        for _ in range(100):
            a = "".join(rng.choices("ACGT", k=13))
            b = "".join(rng.choices("ACGT", k=9))
            expected = max([0] + [i for i in range(1, min(len(a), len(b)) + 1) if a[-i:] == b[:i]])
            self.assertEqual(overlap_length(a, b), expected)


class AlignmentTests(unittest.TestCase):
    def test_edit(self):
        self.assertEqual(edit_distance("GATTACA", "GATACA"), 1)
        self.assertEqual(edit_distance("kitten", "sitting"), 3)
        self.assertEqual(edit_distance("", "ABC"), 3)

    def test_glob(self):
        self.assertEqual(global_alignment_score("PLEASANTLY", "MEANLY"), 8)
        self.assertEqual(global_alignment_score("A", "A"), 4)
        self.assertEqual(global_alignment_score("W", ""), -5)
        self.assertEqual(len(BLOSUM62), 400)

    def test_glob_traceback(self):
        result = global_alignment("PLEASANTLY", "MEANLY")
        self.assertEqual(result.first.replace("-", ""), "PLEASANTLY")
        self.assertEqual(result.second.replace("-", ""), "MEANLY")
        score = sum(-5 if "-" in (a, b) else BLOSUM62[(a, b)]
                    for a, b in zip(result.first, result.second))
        self.assertEqual(score, result.score)
        self.assertEqual(result.score, 8)

    def test_score_traceback_agree(self):
        rng = random.Random(9)
        for _ in range(100):
            a = "".join(rng.choices("ACDE", k=rng.randrange(12)))
            b = "".join(rng.choices("ACDE", k=rng.randrange(12)))
            self.assertEqual(global_alignment_score(a, b), global_alignment(a, b).score)
