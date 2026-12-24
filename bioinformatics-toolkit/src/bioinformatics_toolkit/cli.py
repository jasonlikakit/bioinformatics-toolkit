"""Command-line interface for all 27 Rosalind-inspired operations."""

import argparse
import sys
from pathlib import Path

from .alignment import edit_distance, global_alignment, global_alignment_score
from .assembly import assemble_reads, correct_reads, overlap_graph
from .fasta import FastaRecord, parse_fasta, read_fasta
from .population import dominant_probability, gene_orders, log_sequence_probabilities, rabbit_pairs
from .protein import open_reading_frames, protein_mass, splice_translate, translate
from .sequence import (consensus_profile, distance_matrix, hamming_distance, highest_gc,
                       kmer_counts, longest_shared_motif, motif_positions, nucleotide_counts,
                       prefix_function, restriction_sites, reverse_complement, transcribe,
                       transition_transversion_ratio)
from .uniprot import fetch_protein, protein_motif_report

PROBLEMS = {
    "DNA": "Nucleotide counts",
    "RNA": "DNA transcription",
    "REVC": "Reverse complement",
    "FIB": "Population recurrence",
    "GC": "Highest GC content",
    "HAMM": "Hamming distance",
    "IPRB": "Dominant-phenotype probability",
    "PROT": "RNA translation",
    "SUBS": "Overlapping motif positions",
    "CONS": "Consensus and profile",
    "LCSM": "Longest shared motif",
    "ORF": "Six-frame open reading frames",
    "PERM": "Gene-order permutations",
    "PRTM": "Protein residue mass",
    "REVP": "Reverse-complement palindromes",
    "SPLC": "Exact-match intron removal and translation",
    "PROB": "Log sequence probabilities",
    "TRAN": "Transition/transversion ratio",
    "KMER": "k-mer composition",
    "PDST": "Pairwise p-distance matrix",
    "MPRT": "UniProt N-glycosylation motif search",
    "GRPH": "Suffix-prefix overlap graph",
    "CORR": "Single-substitution read correction",
    "LONG": "Long-overlap read assembly",
    "EDIT": "Levenshtein edit distance",
    "KMP": "Prefix function for efficient exact matching",
    "GLOB": "BLOSUM62 global alignment",
}


def _lines(text: str) -> list[str]:
    return [line.strip() for line in text.splitlines() if line.strip()]


def _records(text: str) -> list[FastaRecord]:
    return parse_fasta(text)


def _sequences(text: str) -> list[str]:
    if text.lstrip().startswith(">"):
        return [record.sequence for record in parse_fasta(text)]
    return [line.upper() for line in _lines(text)]


def _exactly(values: list[str], count: int) -> list[str]:
    if len(values) != count:
        raise ValueError(f"Expected {count} input sequence(s); got {len(values)}")
    return values


def _one(text: str) -> str:
    if text.lstrip().startswith(">"):
        return _exactly(_sequences(text), 1)[0]
    return "".join(text.split()).upper()


def _pair(text: str) -> tuple[str, str]:
    first, second = _exactly(_sequences(text), 2)
    return first, second


def _rows(values) -> str:
    return "\n".join(" ".join(str(item) for item in row) for row in values)


def solve(problem: str, text: str, *, k: int | None = None, sparse: bool = False,
          traceback: bool = False, protein_fasta: str | None = None,
          timeout: float = 15.0) -> str:
    """Evaluate the selected operation and return its formatted output."""
    problem = problem.upper()
    if problem == "DNA":
        return " ".join(map(str, nucleotide_counts(_one(text)).values()))
    if problem == "RNA":
        return transcribe(_one(text))
    if problem == "REVC":
        return reverse_complement(_one(text))
    if problem == "FIB":
        return str(rabbit_pairs(*map(int, _exactly(text.split(), 2))))
    if problem == "GC":
        identifier, percentage = highest_gc(_records(text))
        return f"{identifier}\n{percentage:.6f}"
    if problem == "HAMM":
        return str(hamming_distance(*_pair(text)))
    if problem == "IPRB":
        return f"{dominant_probability(*map(int, _exactly(text.split(), 3))):.8f}"
    if problem == "PROT":
        return translate(_one(text))
    if problem == "SUBS":
        return " ".join(map(str, motif_positions(*_pair(text))))
    if problem == "CONS":
        consensus, profile = consensus_profile(_sequences(text))
        return consensus + "\n" + "\n".join(f"{base}: " + " ".join(map(str, counts))
                                            for base, counts in profile.items())
    if problem == "LCSM":
        return longest_shared_motif(_sequences(text))
    if problem == "ORF":
        return "\n".join(open_reading_frames(_one(text)))
    if problem == "PERM":
        n = int(text.strip())
        if n > 9:
            raise ValueError("CLI permutation enumeration is limited to n <= 9")
        count, orders = gene_orders(n)
        return str(count) + "\n" + _rows(orders)
    if problem == "PRTM":
        return f"{protein_mass(_one(text)):.5f}"
    if problem == "REVP":
        return _rows(restriction_sites(_one(text)))
    if problem == "SPLC":
        sequences = _sequences(text)
        if not sequences:
            raise ValueError("SPLC requires coding DNA followed by introns")
        return splice_translate(sequences[0], sequences[1:])
    if problem == "PROB":
        lines = _exactly(_lines(text), 2)
        return " ".join(f"{value:.6f}" for value in
                        log_sequence_probabilities(lines[0], list(map(float, lines[1].split()))))
    if problem == "TRAN":
        return f"{transition_transversion_ratio(*_pair(text)):.8f}"
    if problem == "KMER":
        counts = kmer_counts(_one(text), 4 if k is None else k, include_zero=not sparse)
        return _rows(counts.items()) if sparse else " ".join(map(str, counts.values()))
    if problem == "PDST":
        return _rows([[f"{x:.6f}" for x in row] for row in distance_matrix(_sequences(text))])
    if problem == "MPRT":
        accessions = _lines(text)
        if protein_fasta:
            records = {record.id: record.sequence for record in read_fasta(protein_fasta)}

            def local_fetch(accession: str) -> str:
                key = accession if accession in records else accession.split("_", 1)[0]
                if key not in records:
                    raise ValueError(f"Local protein FASTA lacks accession {accession}")
                return records[key]

            report = protein_motif_report(accessions, fetcher=local_fetch)
        else:
            report = protein_motif_report(accessions, fetcher=lambda key: fetch_protein(key, timeout))
        return "\n".join(f"{key}\n" + " ".join(map(str, positions))
                         for key, positions in report.items())
    if problem == "GRPH":
        return _rows(overlap_graph(_records(text), 3 if k is None else k))
    if problem == "CORR":
        return "\n".join(f"{first}->{second}" for first, second in correct_reads(_sequences(text)))
    if problem == "LONG":
        return assemble_reads(_sequences(text))
    if problem == "EDIT":
        return str(edit_distance(*_pair(text)))
    if problem == "KMP":
        return " ".join(map(str, prefix_function(_one(text))))
    if problem == "GLOB":
        first, second = _pair(text)
        if traceback:
            result = global_alignment(first, second)
            return f"{result.score}\n{result.first}\n{result.second}"
        return str(global_alignment_score(first, second))
    raise ValueError(f"Unknown problem: {problem}")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="bioinfo",
                                     description="Educational bioinformatics and sequence analysis toolkit")
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser("list", help="List all 27 problem IDs and operations")
    solver = subparsers.add_parser("solve", help="Run a specific algorithm on a file or stdin")
    solver.add_argument("problem", type=str.upper, choices=list(PROBLEMS),
                        help="Rosalind problem ID (case insensitive)")
    solver.add_argument("input", nargs="?", default="-", help="Input path, or - for stdin")
    solver.add_argument("-o", "--output", help="Write the result to a file")
    solver.add_argument("-k", type=int, help="KMER or GRPH window length")
    solver.add_argument("--sparse", action="store_true", help="KMER: print only observed k-mers")
    solver.add_argument("--traceback", action="store_true", help="GLOB: include aligned strings")
    solver.add_argument("--protein-fasta", help="MPRT: use local protein FASTA instead of HTTP")
    solver.add_argument("--timeout", type=float, default=15.0, help="MPRT HTTP timeout in seconds")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _parser()
    options = parser.parse_args(argv)
    if options.command == "list":
        print("\n".join(f"{key:5} {description}" for key, description in PROBLEMS.items()))
        return 0
    try:
        if options.k is not None and options.problem not in ("KMER", "GRPH"):
            raise ValueError("-k applies only to KMER or GRPH")
        if options.sparse and options.problem != "KMER":
            raise ValueError("--sparse applies only to KMER")
        if options.traceback and options.problem != "GLOB":
            raise ValueError("--traceback applies only to GLOB")
        if options.protein_fasta and options.problem != "MPRT":
            raise ValueError("--protein-fasta applies only to MPRT")
        text = sys.stdin.read() if options.input == "-" else Path(options.input).read_text(encoding="utf-8")
        result = solve(options.problem, text, k=options.k, sparse=options.sparse,
                       traceback=options.traceback, protein_fasta=options.protein_fasta,
                       timeout=options.timeout)
        if options.output:
            Path(options.output).write_text(result + "\n", encoding="utf-8")
        else:
            print(result)
    except (ValueError, OSError, RuntimeError) as exc:
        parser.exit(2, f"bioinfo: error: {exc}\n")
    return 0
