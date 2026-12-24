"""Overlap graphs, single-substitution read correction, and toy assembly."""

from collections import Counter, defaultdict
from typing import Sequence

from .fasta import FastaRecord
from .sequence import dna_sequence, hamming_distance, reverse_complement, prefix_function


def overlap_graph(records: Sequence[FastaRecord], k: int = 3) -> list[tuple[str, str]]:
    """GRPH — directed suffix-to-prefix overlaps of exactly k bases."""
    if k < 1:
        raise ValueError("Overlap length must be positive")
    if len({r.id for r in records}) != len(records):
        raise ValueError("Record identifiers must be unique")
    normalized = [(r.id, dna_sequence(r.sequence)) for r in records]
    prefixes: dict[str, list[str]] = defaultdict(list)
    for identifier, sequence in normalized:
        if len(sequence) >= k:
            prefixes[sequence[:k]].append(identifier)
    edges = []
    for identifier, sequence in normalized:
        if len(sequence) >= k:
            edges.extend((identifier, target) for target in prefixes[sequence[-k:]]
                         if identifier != target)
    return edges


def correct_reads(reads: Sequence[str]) -> list[tuple[str, str]]:
    """CORR — correct singleton reads to a unique trusted read/orientation.

    A reverse-complement pair belongs to the same canonical group. Groups
    observed >= 2 times are trusted. Correction is restricted to exactly
    one substitution, rejecting ambiguous or uncorrectable reads.
    """
    reads = [dna_sequence(read, allow_empty=False) for read in reads]
    if not reads:
        return []
    if any(len(read) != len(reads[0]) for read in reads):
        raise ValueError("Read correction requires equal-length reads")

    def canonical(read: str) -> str:
        return min(read, reverse_complement(read))

    counts = Counter(canonical(read) for read in reads)
    trusted = {orientation for read, count in counts.items() if count >= 2
               for orientation in (read, reverse_complement(read))}
    result = []
    for read in dict.fromkeys(reads):
        if counts[canonical(read)] >= 2:
            continue
        matches = sorted(candidate for candidate in trusted
                         if hamming_distance(read, candidate) == 1)
        if len(matches) != 1:
            raise ValueError(f"Expected one correction for {read}; found {len(matches)}")
        result.append((read, matches[0]))
    return result


def overlap_length(first: str, second: str) -> int:
    """Longest suffix of first equal to a prefix of second in O(n+m)."""
    if not first or not second:
        return 0
    first, second = dna_sequence(first), dna_sequence(second)
    # Separator cannot occur in a validated DNA sequence.
    return prefix_function(second + "#" + first)[-1]


def assemble_reads(reads: Sequence[str]) -> str:
    """LONG — assemble reads under a unique long-overlap chain assumption.

    Duplicate/contained reads are removed. For each read the best suffix-prefix
    overlap must exceed half of both reads. Reject ambiguous/disconnected chains
    rather than pretending to solve general shortest-superstring assembly.
    """
    reads = list(dict.fromkeys(dna_sequence(r, allow_empty=False) for r in reads))
    if not reads:
        raise ValueError("At least one read is required")
    reads = [r for r in reads if not any(r != s and r in s for s in reads)]
    if len(reads) == 1:
        return reads[0]
    successor: dict[int, tuple[int, int]] = {}
    indegree = [0] * len(reads)
    for i, first in enumerate(reads):
        options = []
        for j, second in enumerate(reads):
            if i == j:
                continue
            overlap = overlap_length(first, second)
            if 2 * overlap > max(len(first), len(second)):
                options.append((overlap, j))
        if not options:
            continue
        options.sort(reverse=True)
        if len(options) > 1 and options[0][0] == options[1][0]:
            raise ValueError("Ambiguous best read overlap")
        overlap, j = options[0]
        successor[i] = (j, overlap)
        indegree[j] += 1
        if indegree[j] > 1:
            raise ValueError("Ambiguous overlap chain (multiple predecessors)")
    starts = [i for i, degree in enumerate(indegree) if degree == 0]
    if len(starts) != 1:
        raise ValueError("Reads do not form one unique overlap chain")
    current = starts[0]
    visited = {current}
    contig = reads[current]
    while current in successor:
        target, overlap = successor[current]
        if target in visited:
            raise ValueError("Cycle in overlap chain")
        contig += reads[target][overlap:]
        visited.add(target)
        current = target
    if len(visited) != len(reads):
        raise ValueError("Read collection is disconnected")
    return contig
