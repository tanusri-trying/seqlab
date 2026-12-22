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
- [ ] Benchmark against EMBOSS
- [ ] CLI, Docker
- [ ] Coordinate conversion, REST API (later)
