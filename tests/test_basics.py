import pytest
from seqlab.basics import (
    read_fasta, validate_sequence, hamming_distance,
    percent_identity, kmers, kmer_similarity,
)


def test_read_fasta(tmp_path):
    f = tmp_path / "x.fasta"
    f.write_text(">seq1 first\nACGT\nacgt\n>seq2\nTTTT\n")
    assert read_fasta(f) == {"seq1": "ACGTACGT", "seq2": "TTTT"}


def test_read_fasta_bad_start(tmp_path):
    f = tmp_path / "bad.fasta"
    f.write_text("ACGT\n")
    with pytest.raises(ValueError):
        read_fasta(f)


def test_validate_sequence():
    assert validate_sequence("ACGT", "dna")
    assert not validate_sequence("ACGU1", "dna")
    assert validate_sequence("MKTAYIAK", "protein")
    assert not validate_sequence("", "dna")


def test_hamming_distance():
    assert hamming_distance("GATTACA", "GATTACA") == 0
    assert hamming_distance("karolin", "kathrin") == 3
    with pytest.raises(ValueError):
        hamming_distance("AA", "AAA")


def test_percent_identity():
    assert percent_identity("ACGT", "ACGT") == 100.0
    assert percent_identity("ACGT", "ACGA") == 75.0
    with pytest.raises(ValueError):
        percent_identity("", "")


def test_kmers():
    assert kmers("ACGT", 2) == {"AC", "CG", "GT"}
    with pytest.raises(ValueError):
        kmers("ACGT", 0)


def test_kmer_similarity():
    assert kmer_similarity("ACGTACGT", "ACGTACGT", 3) == 1.0
    assert kmer_similarity("AAAA", "CCCC", 2) == 0.0
