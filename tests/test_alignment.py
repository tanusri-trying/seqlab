import pytest
from seqlab.matrices import BLOSUM62
from seqlab.alignment import needleman_wunsch, smith_waterman, score_alignment


def test_blosum62_is_symmetric_and_complete():
    letters = "ARNDCQEGHILKMFPSTWYV"
    assert len(BLOSUM62) == 400
    for a in letters:
        for b in letters:
            assert BLOSUM62[(a, b)] == BLOSUM62[(b, a)]


def test_blosum62_known_values():
    assert BLOSUM62[("A", "A")] == 4
    assert BLOSUM62[("W", "W")] == 11
    assert BLOSUM62[("C", "C")] == 9
    assert BLOSUM62[("L", "I")] == 2
    assert BLOSUM62[("W", "C")] == -2
    assert BLOSUM62[("D", "E")] == 2


def test_nw_textbook_dna_example():
    # classic example: match +1, mismatch -1, gap -1 gives an optimal score of 0
    score, top, bottom = needleman_wunsch("GCATGCG", "GATTACA", matrix=None, gap=-1)
    assert score == 0
    assert len(top) == len(bottom)


def test_nw_identical_sequences():
    seq = "HEAGAWGHEE"
    score, top, bottom = needleman_wunsch(seq, seq)
    assert top == bottom == seq
    assert score == sum(BLOSUM62[(c, c)] for c in seq)


def test_nw_invariants():
    pairs = [("HEAGAWGHEE", "PAWHEAE"), ("MKTAYIAK", "MKAYIK"), ("GATTACA", "GCATGCA")]
    for a, b in pairs:
        score, top, bottom = needleman_wunsch(a, b)
        assert top.replace("-", "") == a
        assert bottom.replace("-", "") == b
        assert len(top) == len(bottom)
        assert score_alignment(top, bottom) == score
        # swapping the sequences must not change the score
        assert needleman_wunsch(b, a)[0] == score


def test_nw_gap_penalty_changes_score():
    a, b = "HEAGAWGHEE", "PAWHEAE"
    assert needleman_wunsch(a, b, gap=-1)[0] > needleman_wunsch(a, b, gap=-10)[0]


def test_sw_finds_local_region():
    score, top, bottom = smith_waterman("TTTACGTTTT", "GGACGTGG", matrix=None)
    assert score == 4
    assert top == bottom == "ACGT"


def test_sw_invariants():
    a, b = "HEAGAWGHEE", "PAWHEAE"
    score, top, bottom = smith_waterman(a, b)
    assert score > 0
    assert top.replace("-", "") in a
    assert bottom.replace("-", "") in b
    assert score_alignment(top, bottom) == score
    # a local score can never be lower than the global score
    assert score >= needleman_wunsch(a, b)[0]


def test_sw_no_similarity():
    assert smith_waterman("AAAA", "TTTT", matrix=None) == (0, "", "")


def test_unknown_residue_raises():
    with pytest.raises(ValueError):
        needleman_wunsch("AJA", "AAA")
