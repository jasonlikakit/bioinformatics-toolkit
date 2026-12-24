"""Dynamic programming: Levenshtein distance and BLOSUM62 global alignment."""

from dataclasses import dataclass
from .protein import PROTEIN_ALPHABET
from .sequence import clean_sequence

# BLOSUM62, standard 20 amino acids, in conventional ARNDCQEGHILKMFPSTWYV order.
# Henikoff & Henikoff (1992), doi:10.1073/pnas.89.22.10915.
_ORDER = "ARNDCQEGHILKMFPSTWYV"
_MATRIX = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""
_ROWS = [list(map(int, row.split())) for row in _MATRIX.strip().splitlines()]
BLOSUM62 = {(a, b): _ROWS[i][j] for i, a in enumerate(_ORDER)
            for j, b in enumerate(_ORDER)}


def edit_distance(first: str, second: str) -> int:
    """EDIT — Levenshtein edit distance; O(nm) time, O(min(n,m)) memory."""
    if len(first) < len(second):
        first, second = second, first
    previous = list(range(len(second) + 1))
    for i, a in enumerate(first, 1):
        current = [i]
        for j, b in enumerate(second, 1):
            current.append(min(previous[j] + 1, current[j - 1] + 1,
                               previous[j - 1] + (a != b)))
        previous = current
    return previous[-1]


def _inputs(first: str, second: str, gap: int) -> tuple[str, str]:
    if gap < 0:
        raise ValueError("Gap penalty must be a nonnegative cost")
    return clean_sequence(first, PROTEIN_ALPHABET), clean_sequence(second, PROTEIN_ALPHABET)


def global_alignment_score(first: str, second: str, gap: int = 5) -> int:
    """GLOB — Needleman-Wunsch score using BLOSUM62 and linear gap cost.

    Rolling rows give O(min(n,m)) memory. No traceback.
    """
    first, second = _inputs(first, second, gap)
    if len(first) < len(second):
        first, second = second, first
    previous = [-gap * j for j in range(len(second) + 1)]
    for i, a in enumerate(first, 1):
        current = [-gap * i]
        for j, b in enumerate(second, 1):
            current.append(max(previous[j - 1] + BLOSUM62[a, b],
                               previous[j] - gap, current[j - 1] - gap))
        previous = current
    return previous[-1]


@dataclass(frozen=True)
class Alignment:
    score: int
    first: str
    second: str


def global_alignment(first: str, second: str, gap: int = 5) -> Alignment:
    """Needleman-Wunsch traceback with deterministic diagonal/up/left ties.

    Uses O(nm) memory; choose global_alignment_score for larger inputs.
    """
    first, second = _inputs(first, second, gap)
    n, m = len(first), len(second)
    matrix = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        matrix[i][0] = -i * gap
    for j in range(1, m + 1):
        matrix[0][j] = -j * gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            matrix[i][j] = max(matrix[i - 1][j - 1] + BLOSUM62[first[i - 1], second[j - 1]],
                               matrix[i - 1][j] - gap, matrix[i][j - 1] - gap)
    i, j = n, m
    first_result, second_result = [], []
    while i or j:
        if i and j and matrix[i][j] == matrix[i - 1][j - 1] + BLOSUM62[first[i - 1], second[j - 1]]:
            first_result.append(first[i - 1])
            second_result.append(second[j - 1])
            i -= 1
            j -= 1
        elif i and matrix[i][j] == matrix[i - 1][j] - gap:
            first_result.append(first[i - 1])
            second_result.append("-")
            i -= 1
        else:
            first_result.append("-")
            second_result.append(second[j - 1])
            j -= 1
    return Alignment(matrix[n][m], "".join(reversed(first_result)), "".join(reversed(second_result)))
