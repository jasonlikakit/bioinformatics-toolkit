"""DNA composition, motifs, mutation analysis, and string algorithms.

These functions refactor the original Rosalind practice scripts into reusable
utilities. Positions returned by motif and restriction-site routines are 1-based.
"""

from collections import Counter
from itertools import product
from typing import Sequence

from .fasta import FastaRecord

DNA_BASES = "ACGT"
_DNA_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def clean_sequence(sequence: str, alphabet: str, *, allow_empty: bool = True) -> str:
    """Normalize whitespace/case and validate a sequence against an alphabet."""
    sequence = "".join(sequence.split()).upper()
    if not sequence and not allow_empty:
        raise ValueError("Expected a nonempty sequence")
    invalid = set(sequence) - set(alphabet)
    if invalid:
        raise ValueError("Invalid sequence symbol(s): " + ", ".join(sorted(invalid)))
    return sequence


def dna_sequence(sequence: str, *, allow_empty: bool = True) -> str:
    return clean_sequence(sequence, DNA_BASES, allow_empty=allow_empty)


def nucleotide_counts(sequence: str) -> dict[str, int]:
    """DNA — count A, C, G, T in canonical order."""
    counts = Counter(dna_sequence(sequence))
    return {base: counts[base] for base in DNA_BASES}


def transcribe(sequence: str) -> str:
    """RNA — transcribe DNA into RNA."""
    return dna_sequence(sequence).replace("T", "U")


def reverse_complement(sequence: str) -> str:
    """REVC — compute the reverse complement of a DNA strand."""
    return dna_sequence(sequence).translate(_DNA_COMPLEMENT)[::-1]


def gc_content(sequence: str) -> float:
    """GC — percentage of G and C bases in a nonempty DNA sequence."""
    sequence = dna_sequence(sequence, allow_empty=False)
    return 100 * (sequence.count("G") + sequence.count("C")) / len(sequence)


def highest_gc(records: Sequence[FastaRecord]) -> tuple[str, float]:
    """Return the record ID and maximum GC percentage; ties use input order."""
    if not records:
        raise ValueError("At least one FASTA record is required")
    return max(((record.id, gc_content(record.sequence)) for record in records),
               key=lambda result: result[1])


def hamming_distance(first: str, second: str) -> int:
    """HAMM — count mismatched positions in equal-length strings."""
    if len(first) != len(second):
        raise ValueError("Hamming distance requires equal-length sequences")
    return sum(a != b for a, b in zip(first, second))


def motif_positions(sequence: str, motif: str) -> list[int]:
    """SUBS — find all overlapping occurrences, using 1-based positions."""
    if not motif:
        raise ValueError("Motif must not be empty")
    return [i + 1 for i in range(len(sequence) - len(motif) + 1)
            if sequence.startswith(motif, i)]


def consensus_profile(sequences: Sequence[str]) -> tuple[str, dict[str, list[int]]]:
    """CONS — calculate a DNA consensus and per-position nucleotide counts."""
    if not sequences:
        raise ValueError("At least one sequence is required")
    sequences = [dna_sequence(s, allow_empty=False) for s in sequences]
    if any(len(s) != len(sequences[0]) for s in sequences):
        raise ValueError("Consensus requires equal-length sequences")
    profile = {base: [] for base in DNA_BASES}
    for column in zip(*sequences):
        counts = Counter(column)
        for base in DNA_BASES:
            profile[base].append(counts[base])
    consensus = "".join(max(DNA_BASES, key=lambda b: profile[b][i])
                        for i in range(len(sequences[0])))
    return consensus, profile


def longest_shared_motif(sequences: Sequence[str]) -> str:
    """LCSM — longest exact common substring (lexicographic tie break).

    Binary search over motif length; intersect candidate substrings for each
    tested length. Intended for educational datasets, not whole genomes.
    """
    if not sequences:
        raise ValueError("At least one sequence is required")
    sequences = [dna_sequence(s) for s in sequences]
    shortest = min(sequences, key=len)

    def common(length: int) -> set[str]:
        options = {shortest[i:i + length] for i in range(len(shortest) - length + 1)}
        for sequence in sequences:
            options.intersection_update(
                sequence[i:i + length] for i in range(len(sequence) - length + 1))
            if not options:
                break
        return options

    lower, upper = 0, len(shortest)
    best = ""
    while lower <= upper:
        middle = (lower + upper) // 2
        options = common(middle)
        if options:
            best = min(options)
            lower = middle + 1
        else:
            upper = middle - 1
    return best


def restriction_sites(sequence: str, min_length: int = 4,
                      max_length: int = 12) -> list[tuple[int, int]]:
    """REVP — locate reverse-complement palindromes (1-based start, length)."""
    sequence = dna_sequence(sequence)
    if min_length < 1 or max_length < min_length:
        raise ValueError("Invalid restriction-site length range")
    result = []
    for start in range(len(sequence)):
        for length in range(min_length, min(max_length, len(sequence) - start) + 1):
            window = sequence[start:start + length]
            if window == reverse_complement(window):
                result.append((start + 1, length))
    return result


def transition_transversion_ratio(first: str, second: str) -> float:
    """TRAN — ratio of transitions to transversions in aligned DNA strings.

    Returns infinity for transitions without transversions, and NaN for
    identical sequences (undefined 0/0).
    """
    first, second = dna_sequence(first), dna_sequence(second)
    if len(first) != len(second):
        raise ValueError("Transition analysis requires equal-length sequences")
    transitions = transversions = 0
    for a, b in zip(first, second):
        if a == b:
            continue
        if {a, b} in ({"A", "G"}, {"C", "T"}):
            transitions += 1
        else:
            transversions += 1
    if not transversions:
        return float("inf") if transitions else float("nan")
    return transitions / transversions


def kmer_counts(sequence: str, k: int = 4, *, include_zero: bool = True) -> dict[str, int]:
    """KMER — count overlapping k-mers, in lexicographic A,C,G,T order.

    Set include_zero=False for a sparse mapping. Dense output is limited to
    k <= 10 to guard against accidental exponential allocation.
    """
    sequence = dna_sequence(sequence)
    if k < 1:
        raise ValueError("k must be positive")
    if include_zero and k > 10:
        raise ValueError("Dense output requires k <= 10; use sparse counts otherwise")
    counts = Counter(sequence[i:i + k] for i in range(len(sequence) - k + 1))
    if not include_zero:
        return dict(sorted(counts.items()))
    return {"".join(chars): counts["".join(chars)] for chars in product(DNA_BASES, repeat=k)}


def distance_matrix(sequences: Sequence[str]) -> list[list[float]]:
    """PDST — pairwise normalized Hamming (p-distance) matrix."""
    if not sequences:
        raise ValueError("At least one sequence is required")
    sequences = [dna_sequence(s, allow_empty=False) for s in sequences]
    length = len(sequences[0])
    if any(len(s) != length for s in sequences):
        raise ValueError("Distance matrix requires equal-length sequences")
    matrix = [[0.0] * len(sequences) for _ in sequences]
    for i in range(len(sequences)):
        for j in range(i + 1, len(sequences)):
            matrix[i][j] = matrix[j][i] = hamming_distance(sequences[i], sequences[j]) / length
    return matrix


def prefix_function(pattern: str) -> list[int]:
    """KMP — longest proper prefix that is also a suffix at each position."""
    prefix = [0] * len(pattern)
    for i in range(1, len(pattern)):
        j = prefix[i - 1]
        while j and pattern[i] != pattern[j]:
            j = prefix[j - 1]
        if pattern[i] == pattern[j]:
            j += 1
        prefix[i] = j
    return prefix


def kmp_search(text: str, pattern: str) -> list[int]:
    """Linear-time exact matching, including overlaps; 1-based positions."""
    if not pattern:
        raise ValueError("Pattern must not be empty")
    prefix = prefix_function(pattern)
    result = []
    j = 0
    for i, char in enumerate(text):
        while j and char != pattern[j]:
            j = prefix[j - 1]
        if char == pattern[j]:
            j += 1
        if j == len(pattern):
            result.append(i - len(pattern) + 2)
            j = prefix[j - 1]
    return result
