# SeqLab

![CI](https://github.com/tanusri-trying/seqlab/actions/workflows/ci.yml/badge.svg)

A sequence comparison and alignment toolkit built from scratch in Python,
benchmarked against BLAST and EMBOSS.

## Status
In progress. Implemented so far: FASTA reading, validation, Hamming distance,
percent identity, k-mer similarity, Levenshtein edit distance with traceback.

## Install

    conda create -n seqlab python=3.11 -y
    conda activate seqlab
    pip install -e ".[dev]"

## Run tests

    pytest -v

## Roadmap
- [x] Sequence basics
- [x] Edit distance (Levenshtein) with traceback
- [x] Global and local alignment (Needleman-Wunsch, Smith-Waterman) with BLOSUM62
- [x] Benchmark against EMBOSS
- [ ] CLI, Docker
- [ ] Coordinate conversion, REST API (later)

## Benchmark vs EMBOSS

SeqLab's Needleman-Wunsch and Smith-Waterman (BLOSUM62, linear gap penalty 4)
were compared with EMBOSS `needle` and `water` on synthetic protein pairs at
10-70% divergence plus a fragment pair. Full table: `results/benchmark.csv`.

Reproduce it:

    sudo apt install emboss
    pip install matplotlib
    python scripts/benchmark.py

![Gap penalty effect](results/gap_penalty.png)
