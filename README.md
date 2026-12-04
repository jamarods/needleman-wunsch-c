# Needleman–Wunsch Sequence Alignment in C

A C implementation of the Needleman–Wunsch algorithm for global protein sequence alignment, developed as part of a university programming assignment.

The project uses the BLOSUM62 substitution matrix and supports configurable gap penalties. It also includes additional tools for FASTA sequence analysis, alignment event classification, and brute-force validation.

## Features

- Global sequence alignment using the Needleman–Wunsch dynamic programming algorithm.
- BLOSUM62 substitution matrix for amino acid scoring.
- Configurable gap penalty.
- Multiple protein sequence comparison using FASTA files.
- Identification of the most similar sequence for each protein.
- Classification of alignment events: matches, substitutions, insertions, and deletions.
- Brute-force validation of optimal alignment scores.

## Project Structure

```text
needleman-wunsch-c/
├── docs/
│   └── documentacao.pdf
├── src/
│   ├── escopo_alinhamento.c
│   ├── multiplos.c
│   ├── eventos.c
│   └── validador_fb.c
├── tests/
│   ├── teste1.fasta
│   └── teste2.fasta
└── README.md
```

## Implementations

### 1. Global Sequence Alignment

`escopo_alinhamento.c`

Implements the Needleman–Wunsch algorithm using dynamic programming.

The program:
- Builds a scoring matrix based on the two input sequences.
- Uses BLOSUM62 to score amino acid substitutions.
- Applies a configurable gap penalty.
- Reconstructs an optimal global alignment through traceback.

### 2. Multiple Sequence Comparison

`multiplos.c`

Reads protein sequences from a multi-FASTA file and calculates pairwise alignment scores.

The program:
- Parses protein identifiers and sequences from a FASTA file.
- Computes a pairwise score matrix.
- Identifies the most similar protein for each sequence, excluding self-comparisons.

### 3. Alignment Event Classification

`eventos.c`

Analyzes an optimal alignment and classifies its columns into:

- Matches
- Substitutions
- Insertions
- Deletions

It also reports the original sequence positions associated with substitutions and indels.

### 4. Brute-Force Validation

`validador_fb.c`

Implements a recursive brute-force algorithm that explores possible alignment paths and compares the resulting optimal score against the dynamic programming implementation.

The program reports:
- The number of alignments examined.
- The number of optimal alignments.
- Whether the brute-force and dynamic programming scores agree.

Because of its exponential time complexity, this implementation is intended for short sequences.

## Compilation

The programs can be compiled independently using GCC with the C11 standard and compiler warnings enabled.

```bash
gcc -std=c11 -Wall -Wextra -Wpedantic src/escopo_alinhamento.c -o alinhamento

gcc -std=c11 -Wall -Wextra -Wpedantic src/multiplos.c -o multiplos

gcc -std=c11 -Wall -Wextra -Wpedantic src/eventos.c -o eventos

gcc -std=c11 -Wall -Wextra -Wpedantic src/validador_fb.c -o validador_fb
```

## Usage

### Global Alignment

```bash
./alinhamento DRQT DRET -5
```

Arguments:
1. First amino acid sequence.
2. Second amino acid sequence.
3. Gap penalty.

### Multiple Sequence Comparison

```bash
./multiplos tests/teste1.fasta -5
```

Arguments:
1. Multi-FASTA input file.
2. Gap penalty.

### Alignment Event Classification

```bash
./eventos DRQT DRET -5
```

Arguments:
1. First amino acid sequence.
2. Second amino acid sequence.
3. Gap penalty.

### Brute-Force Validation

```bash
./validador_fb DRQT DRET -5
```

Arguments:
1. First amino acid sequence.
2. Second amino acid sequence.
3. Gap penalty.

## Tests

The `tests/` directory contains FASTA input files used to test the multiple sequence comparison program.

Additional test cases were executed to verify:

- Alignments with and without gaps.
- Pairwise scoring of multiple protein sequences.
- Correct classification of alignment events.
- Agreement between dynamic programming and brute-force results.
- Cases with multiple optimal alignments.

All four programs were compiled using GCC with `-Wall -Wextra -Wpedantic` and tested with the cases described above.

## Implementation Details

The dynamic programming implementation uses separate matrices for alignment scores and traceback directions.

The brute-force implementation recursively explores the possible alignment operations, providing an independent way to validate the optimal score obtained through dynamic programming.

The multiple sequence comparison program takes advantage of the symmetry of the BLOSUM62 substitution matrix and the use of the same gap penalty when computing pairwise scores.

## Documentation

Additional implementation details and assignment documentation are available in [`docs/documentacao.pdf`](docs/documentacao.pdf).

## Credits

This project was developed as part of a university programming assignment.

The original starter code and assignment specifications were provided by the course instructor. The implementation and extensions were developed based on those materials.