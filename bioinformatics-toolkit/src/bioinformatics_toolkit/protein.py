"""Translation, splicing, open reading frames, and protein motifs."""

import re
from typing import Sequence

from .sequence import clean_sequence, dna_sequence, reverse_complement, transcribe, motif_positions

# Standard nuclear genetic code (RNA codons in U,C,A,G order).
_CODON_BASES = "UCAG"
_AMINO_ACIDS = ("FFLLSSSSYY**CC*W"
                "LLLLPPPPHHQQRRRR"
                "IIIMTTTTNNKKSSRR"
                "VVVVAAAADDEEGGGG")
CODONS = dict(zip((a + b + c for a in _CODON_BASES for b in _CODON_BASES
                  for c in _CODON_BASES), _AMINO_ACIDS))
PROTEIN_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
RESIDUE_MASS = dict(zip(PROTEIN_ALPHABET, [
    71.03711, 103.00919, 115.02694, 129.04259, 147.06841,
    57.02146, 137.05891, 113.08406, 128.09496, 113.08406,
    131.04049, 114.04293, 97.05276, 128.05858, 156.10111,
    87.03203, 101.04768, 99.06841, 186.07931, 163.06333,
]))


def translate(rna: str) -> str:
    """PROT — translate RNA in frame zero, terminating at the first stop.

    Trailing incomplete codons are ignored; only standard RNA bases accepted.
    """
    rna = clean_sequence(rna, "ACGU")
    result = []
    for i in range(0, len(rna) - 2, 3):
        amino_acid = CODONS[rna[i:i + 3]]
        if amino_acid == "*":
            break
        result.append(amino_acid)
    return "".join(result)


def open_reading_frames(dna: str) -> list[str]:
    """ORF — distinct complete AUG-to-stop peptides in all six frames."""
    dna = dna_sequence(dna)
    proteins = set()
    for strand in (dna, reverse_complement(dna)):
        rna = transcribe(strand)
        for offset in range(3):
            active_starts = []
            for i in range(offset, len(rna) - 2, 3):
                codon = rna[i:i + 3]
                if codon == "AUG":
                    active_starts.append(i)
                elif CODONS[codon] == "*":
                    for start in active_starts:
                        proteins.add(translate(rna[start:i + 3]))
                    active_starts.clear()
    return sorted(proteins)


def protein_mass(protein: str) -> float:
    """PRTM — sum monoisotopic amino-acid residue masses (Da; no terminal water)."""
    protein = clean_sequence(protein, PROTEIN_ALPHABET)
    return sum(RESIDUE_MASS[aa] for aa in protein)


def splice_dna(dna: str, introns: Sequence[str]) -> str:
    """Remove exact intron occurrences from original coordinates.

    This is the educational exact-match splicing model, not a splice-site
    predictor. Introns absent from the input cause a clear error.
    """
    dna = dna_sequence(dna)
    remove = [False] * len(dna)
    for intron in introns:
        intron = dna_sequence(intron, allow_empty=False)
        positions = motif_positions(dna, intron)
        if not positions:
            raise ValueError(f"Intron not present in DNA: {intron}")
        for pos in positions:
            for i in range(pos - 1, pos - 1 + len(intron)):
                remove[i] = True
    return "".join(base for i, base in enumerate(dna) if not remove[i])


def splice_translate(dna: str, introns: Sequence[str]) -> str:
    """SPLC — remove introns, transcribe the coding DNA, and translate."""
    return translate(transcribe(splice_dna(dna, introns)))


def nglycosylation_positions(protein: str) -> list[int]:
    """MPRT — match N{P}[ST]{P}, including overlapping sites (1-based)."""
    protein = "".join(protein.split()).upper()
    if any(not ("A" <= char <= "Z") for char in protein):
        raise ValueError("Protein sequence must contain amino-acid letters")
    return [match.start() + 1 for match in re.finditer(r"(?=N[^P][ST][^P])", protein)]
