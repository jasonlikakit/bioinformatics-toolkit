import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from bioinformatics_toolkit.cli import PROBLEMS, solve


class CLITests(unittest.TestCase):
    def test_all_27_operations(self):
        pair = ">a\nAAAA\n>b\nAATT\n"
        cases = {
            "DNA": ("AACGT", "2 1 1 1"),
            "RNA": ("GATTACA", "GAUUACA"),
            "REVC": ("AGT", "ACT"),
            "FIB": ("5 3", "19"),
            "GC": (pair, "a\n0.000000"),
            "HAMM": ("AAAA\nAATT", "2"),
            "IPRB": ("2 0 0", "1.00000000"),
            "PROT": ("AUGGCUUAA", "MA"),
            "SUBS": ("AAAA\nAA", "1 2 3"),
            "CONS": (pair, "AAAA\nA: 2 2 1 1\nC: 0 0 0 0\nG: 0 0 0 0\nT: 0 0 1 1"),
            "LCSM": (pair, "AA"),
            "ORF": (">one\nATGTAA", "M"),
            "PERM": ("2", "2\n1 2\n2 1"),
            "PRTM": ("AC", "174.04630"),
            "REVP": (">one\nATAT", "1 4"),
            "SPLC": (">one\nATGCCCGCTTAA\n>intron\nCCC", "MA"),
            "PROB": ("A\n0.5", "-0.602060"),
            "TRAN": (">a\nAC\n>b\nGA", "1.00000000"),
            "KMER": ("AAAA", "1" + " 0" * 255),
            "PDST": (pair, "0.000000 0.500000\n0.500000 0.000000"),
            "GRPH": (">a\nAAATTT\n>b\nTTTCCC", "a b"),
            "CORR": (">a\nAAAA\n>b\nTTTT\n>c\nAAAT", "AAAT->AAAA"),
            "LONG": (">a\nAAACCCG\n>b\nCCCGTTT", "AAACCCGTTT"),
            "EDIT": (">a\nAC\n>b\nAT", "1"),
            "KMP": (">a\nACACA", "0 0 1 2 3"),
            "GLOB": (">a\nPLEASANTLY\n>b\nMEANLY", "8"),
        }
        self.assertEqual(set(cases) | {"MPRT"}, set(PROBLEMS))
        for problem, (input_text, expected) in cases.items():
            with self.subTest(problem=problem):
                self.assertEqual(solve(problem, input_text), expected)
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "proteins.fasta"
            fasta.write_text(">P12345\nNAST\n>P67890\nAAAA\n")
            self.assertEqual(solve("MPRT", "P12345_HUMAN\nP67890", protein_fasta=str(fasta)),
                             "P12345_HUMAN\n1")

    def test_cli_subprocess_and_errors(self):
        command = [sys.executable, "-m", "bioinformatics_toolkit"]
        result = subprocess.run(command + ["solve", "dna"], input="AACGT\n", text=True,
                                capture_output=True, check=True)
        self.assertEqual(result.stdout.strip(), "2 1 1 1")
        result = subprocess.run(command + ["list"], text=True, capture_output=True, check=True)
        self.assertEqual(len(result.stdout.splitlines()), 27)
        result = subprocess.run(command + ["solve", "DNA"], input="XX", text=True, capture_output=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn("Invalid sequence", result.stderr)
