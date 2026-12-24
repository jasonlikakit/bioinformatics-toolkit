# Python Bioinformatics Toolkit

A small, modular Python toolkit for learning computational biology and scientific
software development. It brings together 27 Rosalind-inspired operations, from
sequence composition and transcription to read correction, genome assembly, and
dynamic programming-based protein alignment.

The toolkit works with plain sequence input and FASTA files, provides importable
functions and a command-line interface, and uses only the Python standard
library. UniProt retrieval requires an internet connection.

## Quick start

Requires Python 3.10 or newer.

```bash
git clone https://github.com/jasonlikakit/bioinformatics-toolkit.git
cd bioinformatics-toolkit

python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .

bioinfo list
bioinfo solve DNA examples/dna.txt
```

On Windows, use `.venv\Scripts\activate` instead of the shell activation command.
If you want to run the repository without installing it, use:

```bash
PYTHONPATH=src python -m bioinformatics_toolkit list
PYTHONPATH=src python -m bioinformatics_toolkit solve DNA examples/dna.txt
```

## Examples

**Nucleotide composition**

```bash
bioinfo solve DNA examples/dna.txt
# 3 3 3 3
```

**k-mer composition, p-distance, and consensus**

```bash
bioinfo solve KMER examples/dna.txt -k 3 --sparse
bioinfo solve PDST examples/aligned_dna.fasta
bioinfo solve CONS examples/aligned_dna.fasta
```

**Read assembly**

```bash
bioinfo solve LONG examples/reads.fasta
# ATTAGACCTGCCGGAATAC
```

**Protein alignment**

```bash
bioinfo solve GLOB examples/protein_pair.fasta --traceback
```

The first output line is the Needleman–Wunsch alignment score using BLOSUM62
with a gap cost of 5; the next two lines are aligned proteins.

**Protein motif search with UniProt**

```bash
bioinfo solve MPRT examples/accessions.txt --protein-fasta examples/local_proteins.fasta

# Query a real UniProt accession instead:
printf 'P69905\n' | bioinfo solve MPRT -
```

The offline example uses explicitly synthetic protein sequences. The live option
fetches protein FASTA records from UniProtKB; motif positions are reported
without implying experimental confirmation of glycosylation.

**A reusable Python API**

```python
from bioinformatics_toolkit.fasta import read_fasta
from bioinformatics_toolkit.sequence import consensus_profile, gc_content, kmer_counts
from bioinformatics_toolkit.alignment import global_alignment

records = read_fasta("examples/aligned_dna.fasta")
consensus, profile = consensus_profile([r.sequence for r in records])
print(consensus, gc_content(consensus))

print(kmer_counts("ACGACG", 3, include_zero=False))
alignment = global_alignment("PLEASANTLY", "MEANLY")
print(alignment.score, alignment.first, alignment.second)
```

All commands accept an input file or `-` for standard input. Use `-o results.txt`
to save textual results. See [operation reference](docs/operations.md) for
supported formats, algorithm assumptions, and complexity.

## Project structure

```
bioinformatics-toolkit/
├── src/bioinformatics_toolkit/
│   ├── fasta.py          # FASTA parsing and serialization
│   ├── sequence.py       # DNA, motifs, profiles, k-mers, KMP, distances
│   ├── protein.py        # Translation, splicing, ORFs, protein properties
│   ├── population.py     # Genetics and sequence probabilities
│   ├── assembly.py       # Overlap graphs, correction, read assembly
│   ├── alignment.py      # Edit distance and BLOSUM62 alignment
│   ├── uniprot.py        # UniProt REST adapter and motif reporting
│   └── cli.py            # Command-line interface
├── tests/               # Offline unit tests and CLI integration tests
├── examples/            # Small example inputs and benchmark
├── docs/                # Operation reference and learning roadmap
├── .github/workflows/   # Python test matrix for GitHub Actions
└── pyproject.toml       # Package and CLI configuration
```

## Development and testing

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
```

Tests cover all 27 operations, FASTA parsing, edge cases, CLI calls, random
cross-validation of selected algorithms, and mocked UniProt requests. The
GitHub Actions workflow runs the offline test suite on multiple Python versions.

To explore the runtime tradeoffs of string matching:

```bash
PYTHONPATH=src python examples/benchmark_matching.py
```

This small benchmark compares two implementations on identical synthetic DNA,
verifies matching outputs, and measures median wall-clock time. It is not a
claim of GPU acceleration or a clinical performance benchmark.

## Development background

This project originated from Jason Li's independent Rosalind practice (18
problems completed before packaging). The modular refactor, nine additional
reference implementations, CLI, tests and documentation were AI-assisted.
The [learning roadmap](docs/learning-roadmap.md) records the distinction between
the original practice and the remaining independent reimplementations.

## Scope and limitations

This is an educational implementation, not a validated production genomics
pipeline. Sequences generally use the standard unambiguous DNA/RNA or protein
alphabet. Read assembly assumes a unique long-overlap chain, and read correction
assumes a unique trusted sequence one substitution away. Splicing is an
exact-match exercise, not a biological splice-site detector. The package does
not process patient samples, use GPUs, or make clinical predictions.

## References

- [Rosalind Bioinformatics Stronghold](https://rosalind.info/problems/list-view/) — problem IDs and learning objectives.
- [UniProt API documentation](https://www.uniprot.org/api-documentation/) — protein sequence retrieval.
- Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks.
  *PNAS* (1992). [doi:10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915).
