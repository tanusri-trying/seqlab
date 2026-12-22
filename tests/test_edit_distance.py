from seqlab.edit_distance import levenshtein_distance, levenshtein_traceback


def test_distance_known_values():
    assert levenshtein_distance("kitten", "sitting") == 3
    assert levenshtein_distance("flaw", "lawn") == 2
    assert levenshtein_distance("ACGT", "ACGT") == 0


def test_distance_empty_strings():
    assert levenshtein_distance("", "") == 0
    assert levenshtein_distance("", "ACG") == 3
    assert levenshtein_distance("ACG", "") == 3


def test_distance_is_symmetric():
    assert levenshtein_distance("GATTACA", "GCATGCA") == levenshtein_distance("GCATGCA", "GATTACA")


def test_traceback_kitten_sitting():
    dist, top, bottom, ops = levenshtein_traceback("kitten", "sitting")
    assert dist == 3
    assert ops.count("substitute") == 2
    assert ops.count("insert") == 1
    assert ops.count("delete") == 0


def test_traceback_empty_cases():
    assert levenshtein_traceback("", "abc") == (3, "---", "abc", ["insert"] * 3)
    assert levenshtein_traceback("abc", "") == (3, "abc", "---", ["delete"] * 3)
    assert levenshtein_traceback("", "") == (0, "", "", [])


def test_traceback_properties():
    pairs = [("GATTACA", "GCATGCA"), ("kitten", "sitting"), ("AAAA", "TT"), ("ACGT", "ACGT")]
    for a, b in pairs:
        dist, top, bottom, ops = levenshtein_traceback(a, b)
        assert dist == levenshtein_distance(a, b)
        assert len(top) == len(bottom) == len(ops)
        assert dist == sum(op != "match" for op in ops)
        assert top.replace("-", "") == a
        assert bottom.replace("-", "") == b
