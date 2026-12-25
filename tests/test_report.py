import pytest
from seqlab.report import load_sequence, alignment_stats, format_alignment


def test_load_sequence_raw_string():
    assert load_sequence("  acgt ") == "ACGT"


def test_load_sequence_from_fasta(tmp_path):
    f = tmp_path / "x.fa"
    f.write_text(">one\nAC\nGT\n>two\nTTTT\n")
    assert load_sequence(str(f)) == "ACGT"


def test_load_sequence_rejects_garbage():
    with pytest.raises(ValueError):
        load_sequence("not a sequence 123")
    with pytest.raises(ValueError):
        load_sequence("")


def test_alignment_stats():
    assert alignment_stats("AC-T", "ACGA") == (2, 4, 50.0, 1)
    assert alignment_stats("", "") == (0, 0, 0.0, 0)


def test_format_alignment_marks_identical_columns():
    out = format_alignment("AC-T", "AGGT")
    assert out.splitlines() == ["AC-T", "|  |", "AGGT"]


def test_format_alignment_wraps_long_alignments():
    out = format_alignment("A" * 70, "A" * 70, width=60)
    assert len(out.splitlines()[0]) == 60
