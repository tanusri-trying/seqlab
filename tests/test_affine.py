import random
import pytest
from typer.testing import CliRunner
from seqlab.affine import needleman_wunsch_affine, smith_waterman_affine
from seqlab.alignment import needleman_wunsch, smith_waterman
from seqlab.cli import app
from seqlab.matrices import MATRICES


def test_one_long_gap_costs_open_plus_extensions():
    score, top, bottom = needleman_wunsch_affine(
        "ACGTTTACGT", "ACGACGT", matrix=None, gap_open=2, gap_extend=0.5)
    assert score == 7 - (2 + 2 * 0.5)
    assert bottom.count("-") == 3


@pytest.mark.parametrize("affine, linear", [
    (needleman_wunsch_affine, needleman_wunsch),
    (smith_waterman_affine, smith_waterman),
])
def test_equal_open_and_extend_matches_linear(affine, linear):
    rng = random.Random(1)
    for _ in range(50):
        a, b = ("".join(rng.choices("ARNDCQEGHW", k=rng.randint(1, 20))) for _ in range(2))
        assert affine(a, b, gap_open=4, gap_extend=4)[0] == linear(a, b, gap=-4)[0]


@pytest.mark.parametrize("name", sorted(MATRICES))
def test_matrices_are_symmetric_and_complete(name):
    matrix = MATRICES[name]
    assert len(matrix) == 400
    assert all(matrix[(a, b)] == matrix[(b, a)] for a, b in matrix)


def test_cli_affine():
    args = ["align", "HEAGAWGHEE", "PAWHEAE", "--gap-open", "10", "--gap-extend", "0.5"]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0
    assert "gap open: 10, extend: 0.5" in result.output


def test_cli_needs_both_affine_flags():
    result = CliRunner().invoke(app, ["align", "HEAG", "PAW", "--gap-open", "10"])
    assert result.exit_code == 1
