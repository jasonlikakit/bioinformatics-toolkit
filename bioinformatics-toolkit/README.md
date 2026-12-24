# Python Bioinformatics Toolkit

Solutions to 27 Rosalind problems, packaged as a Python library and command-line
tool. Covers sequence basics, motif search, read correction and assembly, and
protein alignment. Standard library only (UniProt lookups need internet).

## Setup

Requires Python 3.10+.

```bash
git clone https://github.com/jasonlikakit/bioinformatics-toolkit.git
cd bioinformatics-toolkit
python3 -m venv .venv
source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -e .
```

## Usage

```bash
bioinfo list                               # all 27 problem IDs
bioinfo solve DNA examples/dna.txt         # 3 3 3 3
bioinfo solve LONG examples/reads.fasta    # ATTAGACCTGCCGGAATAC
bioinfo solve GLOB examples/protein_pair.fasta --traceback
bioinfo solve KMER examples/dna.txt -k 3 --sparse
bioinfo solve MPRT examples/accessions.txt --protein-fasta examples/local_proteins.fasta
```

Use `-` to read from stdin and `-o` to save output. Without `--protein-fasta`,
`MPRT` fetches sequences from UniProt. The sequences in `local_proteins.fasta`
are made up for offline use.

For problems that take several sequences, use FASTA or one sequence per line
(`GC` and `GRPH` need FASTA). Other inputs:

| ID | Input |
|---|---|
| `FIB` | months and litter size |
| `IPRB` | three genotype counts |
| `PERM` | one integer, up to 9 |
| `PROB` | a DNA string, then a line of GC fractions |
| `SPLC` | the DNA sequence, then the introns |
| `SUBS` | a DNA sequence, then the motif |
| `MPRT` | one UniProt accession per line |

From Python:

```python
from bioinformatics_toolkit.alignment import global_alignment
from bioinformatics_toolkit.sequence import gc_content, kmer_counts

print(gc_content("ATGC"))
print(kmer_counts("ACGACG", 3, include_zero=False))
result = global_alignment("PLEASANTLY", "MEANLY")
print(result.score, result.first, result.second)
```

## Limitations

- `LONG` only works when the reads form a single unambiguous chain.
- `CORR` fixes single substitutions, not insertions or deletions.

## Tests

```bash
python -m unittest discover -s tests -v
```

## Background

I wrote most of the Rosalind solutions myself and used AI to turn them into a
package with a CLI, tests and docs.

Problems are from [Rosalind](https://rosalind.info/problems/list-view/). BLOSUM62
is from Henikoff & Henikoff, *PNAS* (1992),
[doi:10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915).
