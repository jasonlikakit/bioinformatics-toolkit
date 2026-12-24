import math
import random
import unittest

from bioinformatics_toolkit.fasta import FastaRecord, format_fasta, parse_fasta
from bioinformatics_toolkit.sequence import (
    consensus_profile, distance_matrix, gc_content, hamming_distance, highest_gc,
    kmer_counts, kmp_search, longest_shared_motif, motif_positions, nucleotide_counts,
    prefix_function, restriction_sites, reverse_complement, transcribe,
    transition_transversion_ratio,
)


class FastaTests(unittest.TestCase):
    def test_multiline_roundtrip(self):
        records = parse_fasta(">a description\nac\ngt\n\n>b\nGG\n")
        self.assertEqual(records, [FastaRecord("a", "ACGT", "description"), FastaRecord("b", "GG")])
        self.assertEqual(parse_fasta(format_fasta(records, 2)), records)

    def test_malformed_input(self):
        for text in ("ACGT", ">a\n", ">\nACGT", ">a\nAA\n>a\nTT", ""):
            with self.subTest(text=text), self.assertRaises(ValueError):
                parse_fasta(text)


class SequenceTests(unittest.TestCase):
    def test_dna(self):
        self.assertEqual(nucleotide_counts("aCCgTT"), {"A": 1, "C": 2, "G": 1, "T": 2})

    def test_rna(self):
        self.assertEqual(transcribe("attCG"), "AUUCG")

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("AAACCG"), "CGGTTT")
        self.assertEqual(reverse_complement(reverse_complement("CGTAGA")), "CGTAGA")

    def test_gc(self):
        self.assertEqual(gc_content("AGCT"), 50.0)
        self.assertEqual(highest_gc([FastaRecord("a", "AA"), FastaRecord("b", "GC")]), ("b", 100.0))

    def test_hamming(self):
        self.assertEqual(hamming_distance("AGC", "ATG"), 2)
        with self.assertRaises(ValueError):
            hamming_distance("A", "AA")

    def test_rejects_non_dna(self):
        with self.assertRaises(ValueError):
            hamming_distance("AXZ", "AQZ")
        with self.assertRaises(ValueError):
            motif_positions("HELLO", "LL")

    def test_subs(self):
        self.assertEqual(motif_positions("AAAA", "AA"), [1, 2, 3])

    def test_cons(self):
        consensus, profile = consensus_profile(["ACG", "ATG", "ACG"])
        self.assertEqual(consensus, "ACG")
        self.assertEqual(profile, {"A": [3, 0, 0], "C": [0, 2, 0], "G": [0, 0, 3], "T": [0, 1, 0]})

    def test_lcsm(self):
        self.assertEqual(longest_shared_motif(["TTACGG", "ACGT", "CACGA"]), "ACG")
        self.assertEqual(longest_shared_motif(["AA", "TT"]), "")

    def test_revp(self):
        self.assertIn((1, 4), restriction_sites("ATAT"))
        self.assertEqual(restriction_sites("AAAA"), [])

    def test_tran(self):
        self.assertEqual(transition_transversion_ratio("AGCT", "GACA"), 2.0)
        self.assertTrue(math.isinf(transition_transversion_ratio("A", "G")))
        self.assertTrue(math.isnan(transition_transversion_ratio("C", "C")))

    def test_kmer(self):
        counts = kmer_counts("AAAA", 2)
        self.assertEqual(len(counts), 16)
        self.assertEqual(list(counts)[:2], ["AA", "AC"])
        self.assertEqual(counts["AA"], 3)
        self.assertEqual(sum(counts.values()), 3)
        self.assertEqual(kmer_counts("ACAC", 2, include_zero=False), {"AC": 2, "CA": 1})
        self.assertEqual(len(kmer_counts("ACGT")), 256)

    def test_pdst(self):
        self.assertEqual(distance_matrix(["AAAA", "AATT", "TTTT"]),
                         [[0., .5, 1.], [.5, 0., .5], [1., .5, 0.]])

    def test_kmp(self):
        self.assertEqual(prefix_function("ABABACA"), [0, 0, 1, 2, 3, 0, 1])
        self.assertEqual(kmp_search("AAAAA", "AAA"), [1, 2, 3])
        self.assertEqual(prefix_function(""), [])

    def test_kmp_matches_brute_force(self):
        rng = random.Random(42)
        for _ in range(100):
            text = "".join(rng.choices("ACGT", k=30))
            pattern = "".join(rng.choices("ACGT", k=rng.randint(1, 6)))
            self.assertEqual(kmp_search(text, pattern), motif_positions(text, pattern))

    def test_invalid_dna(self):
        with self.assertRaises(ValueError):
            nucleotide_counts("AX")
        with self.assertRaises(ValueError):
            gc_content("")
        with self.assertRaises(ValueError):
            consensus_profile(["AA", "A"])
