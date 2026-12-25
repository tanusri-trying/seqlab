"""Command line interface for SeqLab, built with Typer."""

from enum import Enum
from importlib.metadata import version as pkg_version

import typer

from seqlab.alignment import needleman_wunsch, smith_waterman
from seqlab.edit_distance import levenshtein_distance, levenshtein_traceback
from seqlab.matrices import BLOSUM62
from seqlab.report import alignment_stats, format_alignment, load_sequence

app = typer.Typer(
    help="SeqLab: sequence comparison and alignment toolkit.",
    no_args_is_help=True,
    add_completion=False,
)


class Mode(str, Enum):
    global_ = "global"
    local = "local"


class Matrix(str, Enum):
    blosum62 = "blosum62"
    dna = "dna"


def _fail(message):
    typer.secho(f"Error: {message}", fg=typer.colors.RED, err=True)
    raise typer.Exit(code=1)


@app.command()
def align(
    seq1: str = typer.Argument(..., help="FASTA file or raw sequence"),
    seq2: str = typer.Argument(..., help="FASTA file or raw sequence"),
    mode: Mode = typer.Option(Mode.global_, "--mode", "-m", help="global or local alignment"),
    matrix: Matrix = typer.Option(Matrix.blosum62, "--matrix", help="blosum62 for proteins, dna for +1/-1"),
    gap: int = typer.Option(4, "--gap", "-g", min=0, help="Penalty per gap column (positive number)"),
):
    """Align two sequences (Needleman-Wunsch or Smith-Waterman)."""
    try:
        a, b = load_sequence(seq1), load_sequence(seq2)
        scoring = BLOSUM62 if matrix == Matrix.blosum62 else None
        func = needleman_wunsch if mode == Mode.global_ else smith_waterman
        score, top, bottom = func(a, b, matrix=scoring, gap=-gap)
    except ValueError as err:
        _fail(str(err))
    matches, length, pct, gaps = alignment_stats(top, bottom)
    typer.echo(f"Mode: {mode.value} | matrix: {matrix.value} | gap penalty: {gap}")
    typer.echo(f"Score: {score}")
    typer.echo(f"Identity: {matches}/{length} ({pct:.1f}%) | gap columns: {gaps}")
    if top:
        typer.echo("")
        typer.echo(format_alignment(top, bottom))


@app.command("edit-distance")
def edit_distance(
    seq1: str = typer.Argument(..., help="FASTA file or raw sequence"),
    seq2: str = typer.Argument(..., help="FASTA file or raw sequence"),
    show_edits: bool = typer.Option(False, "--show-edits", help="Also print the alignment and edit operations"),
):
    """Levenshtein edit distance between two sequences."""
    try:
        a, b = load_sequence(seq1), load_sequence(seq2)
    except ValueError as err:
        _fail(str(err))
    if not show_edits:
        typer.echo(f"Edit distance: {levenshtein_distance(a, b)}")
        return
    dist, top, bottom, ops = levenshtein_traceback(a, b)
    typer.echo(f"Edit distance: {dist}")
    typer.echo("")
    typer.echo(format_alignment(top, bottom))
    typer.echo("")
    typer.echo("Operations: " + ", ".join(ops))


@app.command()
def version():
    """Print the installed SeqLab version."""
    typer.echo(pkg_version("seqlab"))


if __name__ == "__main__":
    app()
