from typer.testing import CliRunner
from seqlab.cli import app

runner = CliRunner()


def test_align_global_protein():
    result = runner.invoke(app, ["align", "HEAGAWGHEE", "PAWHEAE"])
    assert result.exit_code == 0
    assert "Score: 12" in result.output
    assert "Mode: global" in result.output


def test_align_local_protein():
    result = runner.invoke(app, ["align", "HEAGAWGHEE", "PAWHEAE", "--mode", "local"])
    assert result.exit_code == 0
    assert "Score: 25" in result.output


def test_align_dna_matrix():
    result = runner.invoke(app, ["align", "TTTACGTTTT", "GGACGTGG", "-m", "local", "--matrix", "dna"])
    assert result.exit_code == 0
    assert "Score: 4" in result.output


def test_align_bad_residue_fails_cleanly():
    result = runner.invoke(app, ["align", "AJA", "AAA"])
    assert result.exit_code == 1
    assert "Error" in result.output


def test_edit_distance():
    result = runner.invoke(app, ["edit-distance", "kitten", "sitting"])
    assert result.exit_code == 0
    assert "Edit distance: 3" in result.output


def test_edit_distance_show_edits():
    result = runner.invoke(app, ["edit-distance", "kitten", "sitting", "--show-edits"])
    assert result.exit_code == 0
    assert "Operations:" in result.output


def test_align_bad_residue_fails_cleanly():
    result = runner.invoke(app, ["align", "AJA", "AAA"])
    assert result.exit_code == 1
    assert "Error" in result.output


def test_edit_distance():
    result = runner.invoke(app, ["edit-distance", "kitten", "sitting"])
    assert result.exit_code == 0
    assert "Edit distance: 3" in result.output


def test_edit_distance_show_edits():
    result = runner.invoke(app, ["edit-distance", "kitten", "sitting", "--show-edits"])
    assert result.exit_code == 0
    assert "Operations:" in result.output
