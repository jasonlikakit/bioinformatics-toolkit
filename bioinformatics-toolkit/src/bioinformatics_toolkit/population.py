"""Genetics, recurrence relations, and probabilistic sequence analysis."""

from itertools import permutations
from math import factorial, log10
from typing import Iterator, Sequence

from .sequence import dna_sequence


def rabbit_pairs(months: int, litter_size: int) -> int:
    """FIB — population recurrence F(n)=F(n-1)+k*F(n-2)."""
    if months < 1 or litter_size < 1:
        raise ValueError("months and litter_size must be positive")
    if months <= 2:
        return 1
    previous, current = 1, 1
    for _ in range(2, months):
        previous, current = current, current + litter_size * previous
    return current


def dominant_probability(homozygous_dominant: int, heterozygous: int,
                         homozygous_recessive: int) -> float:
    """IPRB — probability of dominant phenotype after random mating."""
    k, m, n = homozygous_dominant, heterozygous, homozygous_recessive
    total = k + m + n
    if min(k, m, n) < 0 or total < 2:
        raise ValueError("Population requires at least two nonnegative counts")
    recessive = (n * (n - 1) + n * m + m * (m - 1) / 4) / (total * (total - 1))
    return 1 - recessive


def gene_orders(n: int) -> tuple[int, Iterator[tuple[int, ...]]]:
    """PERM — count and lazily enumerate permutations of 1 through n."""
    if n < 1:
        raise ValueError("n must be positive")
    return factorial(n), permutations(range(1, n + 1))


def log_sequence_probabilities(dna: str, gc_fractions: Sequence[float]) -> list[float]:
    """PROB — log10 probability under independent GC-biased base sampling.

    Calculate in log space to avoid underflow; impossible outcomes give -inf.
    """
    dna = dna_sequence(dna)
    gc = dna.count("G") + dna.count("C")
    at = len(dna) - gc
    results = []
    for p in gc_fractions:
        if not 0 <= p <= 1:
            raise ValueError("GC fractions must be between zero and one")
        if (gc and p == 0) or (at and p == 1):
            results.append(float("-inf"))
        else:
            results.append((gc * log10(p / 2) if gc else 0.0) +
                           (at * log10((1 - p) / 2) if at else 0.0))
    return results
