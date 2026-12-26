# SeqLab

![CI](https://github.com/tanusri-trying/seqlab/actions/workflows/ci.yml/badge.svg)

A sequence comparison and alignment toolkit built from scratch in Python, with
a command-line interface, validated against EMBOSS, and packaged in Docker.

## What it does

- FASTA reading, sequence validation, Hamming distance, percent identity, k-mer similarity
- Levenshtein edit distance with a traceback that shows the exact edits
- Needleman-Wunsch (global) and Smith-Waterman (local) alignment with the BLOSUM62 matrix and a linear gap penalty
- A `seqlab` command-line tool that prints readable alignment reports
- A benchmark against EMBOSS `needle` and `water`, with a gap penalty study
- 35 automated tests, run on every push with GitHub Actions

## Install

    conda create -n seqlab python=3.11 -y
    conda activate seqlab
    pip install -e ".[dev]"

## Usage

Global alignment of two proteins (Needleman-Wunsch, BLOSUM62):

    seqlab align HEAGAWGHEE PAWHEAE

    Mode: global | matrix: blosum62 | gap penalty: 4
    Score: 12
    Identity: 5/11 (45.5%) | gap columns: 5
    
    HEAGAWGHE-E
        || || |
    --P-AW-HEAE

Local alignment (Smith-Waterman):

    seqlab align HEAGAWGHEE PAWHEAE --mode local

    Mode: local | matrix: blosum62 | gap penalty: 4
    Score: 25
    Identity: 5/7 (71.4%) | gap columns: 2
    
    AWGHE-E
    || || |
    AW-HEAE

DNA alignment with the DNA scoring matrix:

    seqlab align TTTACGTTTT GGACGTGG --mode local --matrix dna

    Mode: local | matrix: dna | gap penalty: 4
    Score: 4
    Identity: 4/4 (100.0%) | gap columns: 0
    
    ACGT
    ||||
    ACGT

Edit distance with the list of edits:

    seqlab edit-distance kitten sitting --show-edits

    Edit distance: 3
    
    KITTEN-
     ||| | 
    SITTING
    
    Operations: substitute, match, match, match, substitute, match, insert

## Docker

    docker build -t seqlab .
    docker run --rm seqlab align HEAGAWGHEE PAWHEAE
    docker run --rm seqlab edit-distance kitten sitting

## Run the tests

    pytest -v

## Benchmark vs EMBOSS

SeqLab's Needleman-Wunsch and Smith-Waterman (BLOSUM62, linear gap penalty 4)
were compared with EMBOSS `needle` and `water` on synthetic protein pairs at
10-70% divergence plus a fragment pair. Full table: `results/benchmark.csv`.

Reproduce it:

    sudo apt install emboss
    pip install matplotlib
    python scripts/benchmark.py

![Gap penalty effect](results/gap_penalty.png)

### Results table

| pair | len_a | len_b | seqlab_global | needle | global_match | seqlab_local | water | local_match |
|---|---|---|---|---|---|---|---|---|
| diverged_10pct | 150 | 145 | 765 | 765.0 | True | 765 | 765.0 | True |
| diverged_30pct | 150 | 146 | 624 | 624.0 | True | 628 | 628.0 | True |
| diverged_50pct | 150 | 147 | 336 | 336.0 | True | 339 | 339.0 | True |
| diverged_70pct | 150 | 150 | 232 | 232.0 | True | 241 | 241.0 | True |
| fragment | 150 | 70 | 117 | 117.0 | True | 437 | 437.0 | True |

## Roadmap

- [x] Sequence basics (FASTA, validation, Hamming, identity, k-mers)
- [x] Edit distance (Levenshtein) with traceback
- [x] Global and local alignment (Needleman-Wunsch, Smith-Waterman) with BLOSUM62
- [x] Benchmark against EMBOSS needle and water
- [x] Command-line interface and Docker image
- [ ] Affine gap penalties
- [ ] Benchmark against local BLAST
- [ ] Coordinate conversion (0/1-based, BED/GFF)
- [ ] REST API (FastAPI) with database storage
