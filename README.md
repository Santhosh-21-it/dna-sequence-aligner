# DNA Sequence Alignment & Mutation Detector (C)

Reads two FASTA nucleotide sequences (A, T, G, C), then:
1. finds the longest common conserved motif,
2. computes the global alignment score with dynamic programming (Needleman-Wunsch),
3. detects point mutations (substitutions, insertions, deletions).

## Build and run
```
gcc -Wall -o dna_aligner dna_aligner.c
./dna_aligner seq1.fasta seq2.fasta output.txt
```
If no file names are given, `seq1.fasta`, `seq2.fasta` and `output.txt` are used.

## Scoring
Match = +1, Mismatch = -1, Gap = -2 (change the `#define` lines at the top of the code).

## Sample files
- `seq1.fasta`, `seq2.fasta` -> `output.txt` (substitutions only)
- `seq3.fasta`, `seq4.fasta` -> `output_indel.txt` (substitution, insertion and deletion)
