# Learning roadmap

The original practice archive is kept separately. This repository exposes a
clean package rather than copying raw Rosalind challenge text, individual
downloaded datasets, and one-off script outputs into a public repository.

## Independent practice completed before packaging (18)

| ID | Topic |
|---|---|
| DNA | Nucleotide composition |
| RNA | DNA transcription |
| REVC | Reverse complements |
| FIB | Population recurrence |
| GC | GC content |
| HAMM | Hamming distance |
| IPRB | Mendelian probability |
| PROT | Protein translation |
| SUBS | Exact motif positions |
| CONS | Consensus and profile |
| LCSM | Shared motif |
| ORF | Open reading frames |
| PERM | Gene-order permutations |
| PRTM | Protein mass |
| REVP | Restriction sites |
| SPLC | RNA splicing |
| PROB | Log probability of DNA |
| TRAN | Transitions and transversions |

## Next nine independent exercises

All nine have reference implementations in this package and working tests.
The independent learning goal is to reconstruct each solution without
consulting the reference code, then compare and test.

- [ ] KMER — k-mer composition
- [ ] PDST — pairwise distance matrix
- [ ] MPRT — protein motif search and UniProt retrieval
- [ ] GRPH — overlap graph
- [ ] CORR — read correction
- [ ] LONG — assembly through long overlaps
- [ ] EDIT — edit distance
- [ ] KMP — prefix table and linear-time string matching
- [ ] GLOB — BLOSUM62 global alignment

## Software engineering milestones

- [x] Separate reusable modules and command-line interface
- [x] Shared FASTA utility
- [x] Tests, offline examples and technical documentation
- [x] GitHub Actions test configuration
- [ ] Run hosted GitHub Actions after publication
- [ ] Replace AI-assisted reference code with independently implemented versions
- [ ] Optional graphical/Streamlit interface, report export and visualizations

The 27 operations are implemented. The optional GUI is not included in this
release.
