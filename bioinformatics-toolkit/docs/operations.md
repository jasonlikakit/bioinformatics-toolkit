# Operation reference

Use `bioinfo solve ID INPUT`, or replace INPUT with `-` for stdin.
The CLI follows the conventional educational result formats. Importable
functions expose typed Python results instead of formatted strings.

## All 27 operations

| ID | Operation | Module / Python function | Input |
|---|---|---|---|
| DNA | Nucleotide composition | `sequence.nucleotide_counts` | Single DNA |
| RNA | Transcription | `sequence.transcribe` | Single DNA |
| REVC | Reverse complement | `sequence.reverse_complement` | Single DNA |
| FIB | Population recurrence | `population.rabbit_pairs` | Two integers: months, litter size |
| GC | GC content | `sequence.highest_gc` | FASTA records |
| HAMM | Hamming distance | `sequence.hamming_distance` | Two equal-length strings |
| IPRB | Dominant phenotype probability | `population.dominant_probability` | Three genotype counts |
| PROT | Protein translation | `protein.translate` | RNA |
| SUBS | Overlapping motif search | `sequence.motif_positions` | Sequence and motif |
| CONS | Consensus and profile | `sequence.consensus_profile` | Equal-length DNA records |
| LCSM | Longest shared substring | `sequence.longest_shared_motif` | DNA records |
| ORF | Six-frame ORF search | `protein.open_reading_frames` | Single DNA |
| PERM | Enumerating gene orders | `population.gene_orders` | One positive integer |
| PRTM | Protein residue mass | `protein.protein_mass` | Protein |
| REVP | Reverse palindromic sites | `sequence.restriction_sites` | Single DNA |
| SPLC | Intron excision and translation | `protein.splice_translate` | DNA record followed by introns |
| PROB | Log sequence probabilities | `population.log_sequence_probabilities` | DNA then space-delimited GC fractions |
| TRAN | Transition/transversion ratio | `sequence.transition_transversion_ratio` | Two aligned DNA records |
| KMER | k-mer composition | `sequence.kmer_counts` | DNA; optional `-k`, `--sparse` |
| PDST | p-distance matrix | `sequence.distance_matrix` | Equal-length DNA records |
| MPRT | UniProt N-glycosylation motif search | `uniprot.protein_motif_report` | One accession per line; optional local protein FASTA |
| GRPH | Overlap graphs | `assembly.overlap_graph` | FASTA; optional `-k` |
| CORR | Error correction in reads | `assembly.correct_reads` | Equal-length DNA reads |
| LONG | Assembly via long overlaps | `assembly.assemble_reads` | DNA reads |
| EDIT | Levenshtein edit distance | `alignment.edit_distance` | Two strings |
| KMP | Prefix function | `sequence.prefix_function` | Single string |
| GLOB | BLOSUM62 global alignment | `alignment.global_alignment_score` | Two proteins; optional `--traceback` |

For operations accepting multiple sequences, use FASTA or one sequence per
nonblank line (GC and GRPH require FASTA identifiers). A single sequence may
be plain or a one-record FASTA. Other input types are specified above.

## Algorithm notes

- **DNA, GC, reverse complement, translation** use linear scans or constant-time
  table lookups per symbol. Sequence inputs are normalized and validated.
- **Consensus/p-distance** require pre-aligned equal-length strings; they do not
  infer alignments. GC is a percentage, while p-distance is a fraction.
- **Shared motifs** use binary search over substring length plus set intersections.
  Suitable for short teaching datasets; substring copies consume memory.
- **KMER** counts overlapping windows and returns a lexicographically ordered
  mapping. Dense output includes missing k-mers with count zero (limited to
  k <= 10); sparse output returns only observed k-mers.
- **KMP** builds a prefix table in O(m) time for a pattern of length m. The
  reusable search function matches a length-n text in O(n + m) time.
- **ORF** explores all three frames on both strands; only start-to-stop
  complete ORFs produce peptides, and duplicate proteins are removed.
- **Read correction** groups reverse complements and requires exactly one
  plausible one-substitution correction per untrusted singleton. It does not
  handle indels, quality scores, or statistical error models.
- **Assembly** removes contained/duplicate reads and tests ordered read pairs
  for strong overlaps using the prefix function. Pairwise overlap detection is
  quadratic in the number of reads; it assumes an unambiguous chain, not a
  general-purpose shortest-superstring solver or assembly graph optimizer.
- **EDIT and GLOB** use O(nm) dynamic programming time and O(min(n,m)) score
  memory; optional global alignment traceback uses O(nm) memory.
- **PROB** computes log10 probabilities directly to avoid underflow; GC
  fractions of 0 or 1 are accepted. Impossible outcomes return negative
  infinity.
- **MPRT** fetches FASTA using the stable accession endpoint, or uses local
  synthetic/public protein FASTA. It reports pattern matches, not validated
  glycosylation sites. Network errors are surfaced with the accession.
- **PERM** enumerates n! orders lazily; CLI output is capped at n=9.

## Examples of data formats

FASTA:

```text
>seq_a
ACGT
>seq_b
ACGA
```

Single-sequence text:

```text
ACGT
```

GC probabilities:

```text
ACGT
0.2 0.5 0.8
```

Output formats are deterministic except that several valid biological
solutions may exist; ties in consensus use A/C/G/T order, shared motifs use
lexicographic order, and alignment traceback favors diagonal before up/left.
